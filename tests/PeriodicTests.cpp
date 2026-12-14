#include "Boundary.h"
#include "Geometry.h"
#include "MPIManager.h"
#include "RNG.h"
#include "SimulationState.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

namespace {
void Check(bool condition, const char *message)
{
    if (!condition)
    {
        std::cerr << "Rank " << MPIRank << ": " << message << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

void CheckNear(double actual, double expected, const char *message)
{
    Check(std::abs(actual - expected) < 1e-9, message);
}

void ConfigureDomain()
{
    X1 = LocalX1 = -2.0;
    X2 = LocalX2 = 6.0;
    Y1 = LocalY1 = -3.0;
    Y2 = LocalY2 = 5.0;
    NX = NY = 16;
    DZ = Weight = MoleculeMass = 1.0;
    BoxX = BoxY = 1000.0; // No obstacle in free-flight and conservation tests.
    BoxWidth = BoxHeight = 2.0;
    PeriodicX = PeriodicY = true;
    LeftRank = RightRank = BottomRank = TopRank = MPI_PROC_NULL;
    NFree = 40.0;
    TFree = 0.0;
    UxFree = UyFree = 2.0;
    Dt = 0.1;
    NP = 0;
    SetupGeometry();
}

void CheckWrappingAndNoInjection()
{
    ConfigureDomain();
    const double starts[][2] = {{6.25, -3.5}, {-18.5, 29.5}, {-2, -3}, {6, 5}};
    const double expected[][2] = {{-1.75, 4.5}, {5.5, -2.5}, {-2, -3}, {-2, -3}};
    NP = 4;
    for (int i = 0; i < NP; ++i)
    {
        P[i] = {{starts[i][0], starts[i][1]}, {1, -2, 3}, 4, 5};
    }
    BoundaryConditions();
    Check(NP == 4, "Periodic faces must neither add nor delete particles");
    for (int i = 0; i < NP; ++i)
    {
        CheckNear(P[i].X[0], expected[i][0], "Incorrect periodic x position");
        CheckNear(P[i].X[1], expected[i][1], "Incorrect periodic y position");
        Check(P[i].V[0] == 1 && P[i].V[1] == -2 && P[i].V[2] == 3,
              "Wrapping changed velocity");
        Check(P[i].ERot == 4 && P[i].EVib == 5, "Wrapping changed internal energy");
    }
    // The injection API must also refuse direct calls for periodic faces.
    for (DomainFace face : {DomainFace::Left, DomainFace::Right, DomainFace::Bottom, DomainFace::Top})
        InjectParticlesAtBoundary(face);
    Check(NP == 4, "Direct injection into a periodic face was not suppressed");
}

void CheckMixedBoundaries()
{
    for (bool periodicX : {false, true})
    {
        ConfigureDomain();
        PeriodicX = periodicX;
        PeriodicY = !periodicX;
        // Entry through the open axis, with several wraps along the tangent axis.
        UxFree = periodicX ? 200.0 : 2.0;
        UyFree = periodicX ? 2.0 : 200.0;
        BoundaryConditions();
        Check(NP == 64, "Mixed boundaries lost or duplicated incoming particles");
        for (int i = 0; i < NP; ++i)
        {
            Check(P[i].X[0] >= X1 && P[i].X[0] < X2
                  && P[i].X[1] >= Y1 && P[i].X[1] < Y2,
                  "Mixed-boundary injection left a particle outside");
            Check(P[i].V[0] == UxFree && P[i].V[1] == UyFree,
                  "Mixed-boundary wrapping changed incoming velocity");
        }

        // Keep one particle on the periodic seam and absorb one through an open face.
        NP = 2;
        P[0].X[0] = periodicX ? X2 : 0.0;
        P[0].X[1] = periodicX ? 0.0 : Y2;
        P[1].X[0] = periodicX ? 0.0 : X2 + 1.0;
        P[1].X[1] = periodicX ? Y1 - 1.0 : 0.0;
        NFree = 0.0;
        BoundaryConditions();
        Check(NP == 1, "An open exit was not absorbed in a mixed domain");
        CheckNear(P[0].X[periodicX ? 0 : 1], periodicX ? X1 : Y1,
                  "Exact periodic seam landing was not retained");
    }
}

void CheckObstacleAcrossSeam()
{
    ConfigureDomain();
    X1 = Y1 = -10.0;
    X2 = Y2 = 10.0;
    BoxX = BoxY = 0.0;
    BoxWidth = BoxHeight = 4.0;
    WallInteraction = WallModel::Specular;

    PCL particle = {{9, 0}, {10, 0, 3}, 4, 5};
    DragCollisionCount = 0;
    MoveParticle(particle, 1.5);
    CheckNear(particle.X[0], -8.0, "Wall after periodic crossing was missed");
    Check(particle.V[0] == -10 && particle.V[2] == 3, "Incorrect reflection after wrapping");
    Check(DragCollisionCount == 1, "Incorrect impact count after wrapping");
    Check(particle.ERot == 4 && particle.EVib == 5, "Specular periodic motion changed internal energy");

    particle = {{9, 9}, {10, 10, 0}};
    DragCollisionCount = 0;
    MoveParticle(particle, 1.5);
    CheckNear(particle.X[0], -8.0, "Incorrect motion through a periodic corner");
    CheckNear(particle.X[1], 4.0, "Incorrect y motion after a wrapped corner impact");
    Check(DragCollisionCount == 1, "Wrapped corner impact was missed");

    particle = {{9.9, 9.9}, {0.3, 0.3, 0}};
    DragCollisionCount = 0;
    MoveParticle(particle, 40.0);
    CheckNear(particle.X[0], -5.9, "Roundoff at a periodic corner skipped an impact");
    CheckNear(particle.X[1], 1.9, "Roundoff at a periodic corner changed the trajectory");
    Check(DragCollisionCount == 1, "Corner roundoff changed the impact count");

    particle = {{-3, 0}, {10, 0, 0}};
    DragCollisionCount = 0;
    MoveParticle(particle, 3.0);
    CheckNear(particle.X[0], -5.0, "Repeated periodic crossings or impacts were missed");
    Check(particle.V[0] == 10 && DragCollisionCount == 2,
          "Incorrect repeated impact handling in a periodic domain");
}

void CheckMPIConservation(bool periodicX, bool periodicY)
{
    ConfigureDomain();
    PeriodicX = periodicX;
    PeriodicY = periodicY;
    X1 = Y1 = 0.0;
    X2 = Y2 = 16.0;
    NFree = 0.0; // The nonperiodic axis has stationary particles and no reservoir.
    Dt = 0.125;
    SetupGeometry();
    SetupMPIDomain();

    int dims[2], periods[2], coords[2];
    MPI_Cart_get(CartesianComm, 2, dims, periods, coords);
    Check(periods[0] == periodicX && periods[1] == periodicY, "Incorrect MPI periodic topology");
    if (periodicX)
        Check(LeftRank != MPI_PROC_NULL && RightRank != MPI_PROC_NULL, "Missing periodic x neighbor");
    if (periodicY)
        Check(BottomRank != MPI_PROC_NULL && TopRank != MPI_PROC_NULL, "Missing periodic y neighbor");

    constexpr int particlesPerRank = 20;
    NP = particlesPerRank;
    for (int i = 0; i < NP; ++i)
    {
        const int id = MPIRank * particlesPerRank + i;
        P[i] = {};
        P[i].X[0] = LocalX1 + (i + 1.0) * (LocalX2 - LocalX1) / (particlesPerRank + 1.0);
        P[i].X[1] = LocalY1 + (particlesPerRank - i) * (LocalY2 - LocalY1) / (particlesPerRank + 1.0);
        P[i].V[0] = periodicX ? (i % 2 ? -275.0 : 263.0) : 0.0;
        P[i].V[1] = periodicY ? (i % 3 ? 251.0 : -289.0) : 0.0;
        P[i].V[2] = id + 0.5;
        P[i].ERot = id + 1; // An immutable identity for detecting loss/duplication.
        P[i].EVib = 2 * id + 3;
    }
    const int total = particlesPerRank * MPISize;
    std::vector<PCL> initial(total);
    MPI_Allgather(P, NP, MPI_PCL, initial.data(), NP, MPI_PCL, MPI_COMM_WORLD);

    for (int step = 1; step <= 100; ++step)
    {
        MoveParticles();
        BoundaryConditions();
        ExchangeParticles();
        Indexing();
        for (int i = 0; i < NP; ++i)
        {
            const int id = static_cast<int>(P[i].ERot) - 1;
            Check(id >= 0 && id < total, "Periodic MPI transfer corrupted particle identity");
            const PCL &original = initial[id];
            for (int axis = 0; axis < 2; ++axis)
            {
                const double unwrapped = original.X[axis] + step * Dt * original.V[axis];
                const double expected = unwrapped - 16.0 * std::floor(unwrapped / 16.0);
                CheckNear(P[i].X[axis], expected, "Periodic trajectory differs from analytic free flight");
            }
            for (int axis = 0; axis < 3; ++axis)
                Check(P[i].V[axis] == original.V[axis], "Periodic MPI transfer changed momentum/kinetic energy");
            Check(P[i].EVib == original.EVib, "Periodic MPI transfer changed vibrational energy");
            Check(ParticleOwnerRank(P[i].X[0], P[i].X[1]) == MPIRank,
                  "Wrapped particle belongs to a different MPI rank");
        }
    }
    std::vector<int> localCounts(total), globalCounts(total);
    for (int i = 0; i < NP; ++i)
        ++localCounts[static_cast<int>(P[i].ERot) - 1];
    MPI_Allreduce(localCounts.data(), globalCounts.data(), total, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    for (int count : globalCounts)
        Check(count == 1, "Periodic MPI motion lost or duplicated a particle");
    MPI_Comm_free(&CartesianComm);
}
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &MPIRank);
    MPI_Comm_size(MPI_COMM_WORLD, &MPISize);
    SetSeed(12345 + MPIRank, 67890 + MPIRank);
    CreateMPIParticleType();
    if (MPIRank == 0)
    {
        CheckWrappingAndNoInjection();
        CheckMixedBoundaries();
        CheckObstacleAcrossSeam();
    }
    for (bool x : {false, true})
        for (bool y : {false, true})
            CheckMPIConservation(x, y);
    MPI_Type_free(&MPI_PCL);
    if (MPIRank == 0)
        std::cout << "Periodic wrapping, mixed injection/exits, obstacle paths, MPI ownership and conservation passed.\n";
    MPI_Finalize();
}
