#include "Boundary.h"
#include "Collision.h"
#include "Geometry.h"
#include "MPIManager.h"
#include "RNG.h"
#include "SimulationState.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>

namespace {
void Check(bool condition, const char *message)
{
    if (!condition)
    {
        std::cerr << "Rank " << MPIRank << ": " << message << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

void ConfigureTestDomain()
{
    X1 = Y1 = LocalX1 = LocalY1 = -1000.0;
    X2 = Y2 = LocalX2 = LocalY2 = 1000.0;
    BoxX = BoxY = 10000.0; // Keep the obstacle away from distribution tests.
    BoxWidth = BoxHeight = 2.0;
    DZ = Weight = 1.0;
    Dt = 0.001;
    MoleculeMass = BOLTZMANN_CONSTANT; // T = 1 gives thermal speed = 1.
    TFree = 1.0;
    RotationalDOF = 2;
    VibrationalMode = true;
    VibrationalTheta = 2.0;
    NP = 0;
}

struct ReferenceFlux
{
    double flux = 0.0;
    double meanSpeed = 0.0;
    double meanSquaredSpeed = 0.0;
};

ReferenceFlux IntegrateFlux(double drift)
{
    // Independent numerical integration of v * Normal(v; drift, 1), v > 0.
    // This checks the implemented flux formula and sampler without reusing them.
    constexpr int intervals = 20000;
    const double end = std::max(12.0, drift + 12.0);
    const double step = end / intervals;
    ReferenceFlux result;
    for (int i = 0; i <= intervals; ++i)
    {
        const double speed = i * step;
        const double density = speed * std::exp(-0.5 * (speed - drift) * (speed - drift))
                             / std::sqrt(2.0 * std::numbers::pi);
        const double coefficient = (i == 0 || i == intervals) ? 1.0 : (i % 2 ? 4.0 : 2.0);
        const double contribution = coefficient * density * step / 3.0;
        result.flux += contribution;
        result.meanSpeed += contribution * speed;
        result.meanSquaredSpeed += contribution * speed * speed;
    }
    result.meanSpeed /= result.flux;
    result.meanSquaredSpeed /= result.flux;
    return result;
}

void CheckFaceDistribution(DomainFace face, double inwardDrift)
{
    ConfigureTestDomain();
    const bool xFace = face == DomainFace::Left || face == DomainFace::Right;
    const int normalAxis = xFace ? 0 : 1;
    const int tangentAxis = 1 - normalAxis;
    const double sign = (face == DomainFace::Left || face == DomainFace::Bottom) ? 1.0 : -1.0;
    const double boundaryPosition = sign > 0.0 ? -1000.0 : 1000.0;
    UxFree = xFace ? sign * inwardDrift : 0.7;
    UyFree = xFace ? 0.7 : sign * inwardDrift;

    const ReferenceFlux reference = IntegrateFlux(inwardDrift);
    constexpr int targetCount = 40000;
    NFree = targetCount / (2000.0 * DZ * Dt * reference.flux);
    InjectParticlesAtBoundary(face);
    Check(std::abs(NP - targetCount) <= 5, "Incorrect incoming particle flux");

    double normal = 0, normalSquared = 0, tangent = 0, tangentSquared = 0;
    double z = 0, zSquared = 0, age = 0, entryPosition = 0, rotation = 0, vibration = 0;
    for (int i = 0; i < NP; ++i)
    {
        const PCL &particle = P[i];
        const double speed = sign * particle.V[normalAxis];
        const double time = (particle.X[normalAxis] - boundaryPosition) / particle.V[normalAxis];
        const double entry = particle.X[tangentAxis] - time * particle.V[tangentAxis];
        Check(speed > 0.0, "Injected normal velocity must point inward");
        Check(time >= 0.0 && time <= Dt * (1.0 + 1e-6), "Invalid time since entry");
        Check(entry >= -1000.0 && entry <= 1000.0, "Entry point outside the face");
        normal += speed;
        normalSquared += speed * speed;
        tangent += particle.V[tangentAxis];
        tangentSquared += std::pow(particle.V[tangentAxis] - 0.7, 2);
        z += particle.V[2];
        zSquared += particle.V[2] * particle.V[2];
        age += time / Dt;
        entryPosition += (entry + 1000.0) / 2000.0;
        rotation += particle.ERot;
        vibration += particle.EVib;
    }
    Check(std::abs(normal / NP - reference.meanSpeed) < 0.02, "Wrong flux-weighted mean speed");
    Check(std::abs(normalSquared / NP / reference.meanSquaredSpeed - 1.0) < 0.035,
          "Wrong flux-weighted second moment");
    Check(std::abs(tangent / NP - 0.7) < 0.025, "Wrong tangential drift");
    Check(std::abs(tangentSquared / NP - 1.0) < 0.035, "Wrong tangential temperature");
    Check(std::abs(z / NP) < 0.025 && std::abs(zSquared / NP - 1.0) < 0.035,
          "Wrong third velocity component");
    Check(std::abs(age / NP - 0.5) < 0.01, "Entry times are not uniform within the step");
    Check(std::abs(entryPosition / NP - 0.5) < 0.01, "Entry points are not uniform along the face");
    Check(std::abs(rotation / NP / BOLTZMANN_CONSTANT - 1.0) < 0.04,
          "Wrong injected rotational energy");
    Check(std::abs(vibration / NP / MeanVibrationalEnergy(TFree) - 1.0) < 0.06,
          "Wrong injected vibrational energy");
}

void CheckSmallFluxAndColdFlow()
{
    ConfigureTestDomain();
    TFree = 0.0;
    UxFree = 2.0;
    UyFree = 0.0;
    NFree = 0.23 / (2000.0 * DZ * Dt * UxFree);
    int total = 0;
    for (int step = 0; step < 20000; ++step)
    {
        NP = 0;
        InjectParticlesAtBoundary(DomainFace::Left);
        Check(NP <= 1, "Fractional flux should create at most one particle per step");
        if (NP == 1)
        {
            Check(P[0].V[0] == 2.0 && P[0].V[1] == 0.0 && P[0].V[2] == 0.0,
                  "Cold injection added thermal motion");
            Check(P[0].ERot == 0.0 && P[0].EVib == 0.0, "Cold injection retained internal energy");
        }
        total += NP;
    }
    Check(std::abs(total - 4600) < 200, "Fractional incoming flux is biased");
    NP = 0;
    InjectParticlesAtBoundary(DomainFace::Right);
    InjectParticlesAtBoundary(DomainFace::Bottom);
    InjectParticlesAtBoundary(DomainFace::Top);
    Check(NP == 0, "Cold outward/tangential flow must not inject");

    // Reused slots must also be cleared when internal modes are disabled at T > 0.
    TFree = 1.0;
    RotationalDOF = 0;
    VibrationalMode = false;
    NFree = 1000.0;
    P[0].ERot = P[0].EVib = 123.0;
    InjectParticlesAtBoundary(DomainFace::Left);
    Check(NP > 0, "Expected thermal injection");
    for (int i = 0; i < NP; ++i)
        Check(P[i].ERot == 0.0 && P[i].EVib == 0.0, "Disabled modes retained internal energy");
}

void CheckObstacleAndExitHandling()
{
    ConfigureTestDomain();
    X1 = LocalX1 = -4.0;
    X2 = LocalX2 = 10.0;
    Y1 = LocalY1 = -1.0;
    Y2 = LocalY2 = 1.0;
    BoxX = BoxY = 0.0;
    BoxWidth = BoxHeight = 4.0;
    WallInteraction = WallModel::Specular;
    TFree = 0.0;
    UxFree = 100.0;
    UyFree = 0.0;
    Dt = 0.1;
    NFree = 500.0; // 10000 arrivals; most reflect and leave during this step.
    DragCollisionCount = 0;
    InjectParticlesAtBoundary(DomainFace::Left);
    int reflected = 0;
    Check(NP > 3500 && NP < 4500, "Incorrect survival after same-step reflection and exit");
    Check(DragCollisionCount > 7500 && DragCollisionCount < 8500, "Injected obstacle impacts were missed");
    for (int i = 0; i < NP; ++i)
    {
        Check(!InsideBox(P[i].X[0], P[i].X[1]), "Injected particle ended inside the obstacle");
        Check(P[i].X[0] > X1 && P[i].X[0] < -2.0, "Injected particle did not reflect or exit correctly");
        if (P[i].V[0] < 0.0)
            ++reflected;
    }
    Check(reflected > 1500, "Injected particles did not use wall scattering");

    LeftRank = RightRank = BottomRank = TopRank = 0; // All faces internal: no injection.
    NP = 3;
    P[0].X[0] = -3.0; P[0].X[1] = 0.0;
    P[1].X[0] = X1 - 1.0; P[1].X[1] = 0.0;
    P[2].X[0] = 0.0; P[2].X[1] = Y2 + 1.0;
    BoundaryConditions();
    Check(NP == 1 && P[0].X[0] == -3.0, "Exit removal or internal-face injection is incorrect");
}

void CheckMPIInjection()
{
    ConfigureTestDomain();
    X1 = Y1 = 0.0;
    X2 = Y2 = 8.0;
    NX = NY = 8;
    TFree = 0.0;
    UxFree = 3.0;
    UyFree = -2.0;
    Dt = 0.1;
    NFree = 40.0;
    SetupGeometry();
    SetupMPIDomain();
    CreateMPIParticleType();

    int localTotal = 0;
    for (int step = 0; step < 100; ++step)
    {
        NP = 0;
        BoundaryConditions();
        int beforeExchange = 0;
        MPI_Allreduce(&NP, &beforeExchange, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
        ExchangeParticles();
        int afterExchange = 0;
        MPI_Allreduce(&NP, &afterExchange, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
        Check(beforeExchange == afterExchange, "MPI exchange changed the injected particle count");
        for (int i = 0; i < NP; ++i)
            Check(ParticleOwnerRank(P[i].X[0], P[i].X[1]) == MPIRank,
                  "Injected particle assigned to wrong MPI rank");
        Indexing();
        localTotal += NP;
    }
    int globalTotal = 0;
    MPI_Allreduce(&localTotal, &globalTotal, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    // Uniform cold flow fills the left/top swept region. Subtract the overlap:
    // n * DZ * (Ly*Ux*Dt + Lx*(-Uy)*Dt - Ux*(-Uy)*Dt^2) = 157.6 survivors/step.
    Check(std::abs(globalTotal - 15760) < 150, "MPI faces duplicated or missed the incoming flux");
    MPI_Type_free(&MPI_PCL);
    MPI_Comm_free(&CartesianComm);
}
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &MPIRank);
    MPI_Comm_size(MPI_COMM_WORLD, &MPISize);
    SetSeed(12345 + 7919 * MPIRank, 67890 + 104729 * MPIRank);
    if (MPIRank == 0)
    {
        for (DomainFace face : {DomainFace::Left, DomainFace::Right, DomainFace::Bottom, DomainFace::Top})
            for (double drift : {-4.0, 0.0, 3.0})
                CheckFaceDistribution(face, drift);
        CheckSmallFluxAndColdFlow();
        CheckObstacleAndExitHandling();
    }
    CheckMPIInjection();
    if (MPIRank == 0)
        std::cout << "Incoming flux, velocity distributions, entry times, internal energies, walls, exits and MPI passed.\n";
    MPI_Finalize();
}
