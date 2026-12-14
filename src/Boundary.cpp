#include "Boundary.h"
#include <iostream>
#include <cstdlib>
#include <cmath>
#include <stdexcept>

#include "SimulationState.h"
#include "RNG.h"
#include "Collision.h"

// Select the box wall interaction here and rebuild after changing it.
WallModel WallInteraction = WallModel::CLL;
double CLLNormalAccommodation = 0.8;
double CLLTangentialAccommodation = 0.8;

const char *WallModelName()
{
    switch (WallInteraction)
    {
        case WallModel::Specular: return "specular";
        case WallModel::Diffuse: return "diffuse";
        case WallModel::CLL: return "cll";
    }
    throw std::invalid_argument("Unknown wall model");
}

namespace {
void SampleGaussianPair(double variance, double &first, double &second)
{
    if (variance == 0.0)
    {
        first = second = 0.0;
        return;
    }
    // The base RNG may reach an endpoint; logarithms require an open interval.
    double uniform;
    do { uniform = brng(); } while (uniform <= 0.0 || uniform >= 1.0);
    const double radius = std::sqrt(-2.0 * variance * std::log(uniform));
    const double angle = 2.0 * M_PI * brng();
    first = radius * std::cos(angle);
    second = radius * std::sin(angle);
}
}

void v2rand_uniform_rect (double &X, double &Y, double a, double b, double c,double d){
	X = a+(b-a)*brng();
	Y = c+(d-c)*brng();
}

double frand_Gaussian (double E, double V){
	return E+sqrt(-2.0*V*log(brng()))*cos(2.0*M_PI*brng());}

void vrand_MB (double *v, double m,double *u,double T){
	double RT = BOLTZMANN_CONSTANT*T/m;
	v[0] = frand_Gaussian (u[0],RT);
	v[1] = frand_Gaussian (u[1],RT);
	v[2] = frand_Gaussian (u[2],RT);
}


void GenerateNewParticles(double minX, double minY, double maxX, double maxY,
                          double numberDensity, double driftX, double driftY,
                          double temperature)
{
    const double volume = (maxX - minX) * (maxY - minY) * DZ;
    const double expectedCount = numberDensity * volume / Weight;
    int count;
    if (expectedCount > 20.0)
    {
        count = static_cast<int>(expectedCount);
        if (brng() < expectedCount - count)
            ++count;
    }
    else
    {
        count = irand_Poisson(expectedCount);
    }

    if (NP + count > MAX_PCL)
        throw std::runtime_error("Particle array capacity exceeded during initialization");

    double drift[3] = {driftX, driftY, 0.0};
    for (int i = NP; i < NP + count; ++i)
    {
        v2rand_uniform_rect(P[i].X[0], P[i].X[1], minX, maxX, minY, maxY);
        vrand_MB(P[i].V, MoleculeMass, drift, temperature);
        P[i].ERot = SampleRotationalEnergy(temperature);
        P[i].EVib = SampleVibrationalEnergy(temperature);
    }
    NP += count;
}

void BoundaryConditions()
{
    // Open boundaries absorb particles which left during this time step.
    // Remove them before injection so their array slots can be reused.
    for (int i = 0; i < NP;)
    {
        const bool outside = P[i].X[0] <= X1 || P[i].X[0] >= X2
                          || P[i].X[1] <= Y1 || P[i].X[1] >= Y2;
        if (outside)
            P[i] = P[--NP];
        else
            ++i;
    }

    // Only ranks on a physical boundary supply incoming freestream particles.
    // Internal MPI faces transfer existing particles in ExchangeParticles().
    if (LeftRank == MPI_PROC_NULL)
        InjectParticlesAtBoundary(DomainFace::Left);
    if (RightRank == MPI_PROC_NULL)
        InjectParticlesAtBoundary(DomainFace::Right);
    if (BottomRank == MPI_PROC_NULL)
        InjectParticlesAtBoundary(DomainFace::Bottom);
    if (TopRank == MPI_PROC_NULL)
        InjectParticlesAtBoundary(DomainFace::Top);
}

void DiffuseScattering(
    double *v,
    double m,
    double Tw,
    double Nx,
    double Ny
)
{
    double RTw = BOLTZMANN_CONSTANT * Tw / m;

    // Normal velocity: molecules leave the wall
    double Vn = frand_Rayleigh(sqrt(RTw));

    // Tangential velocity
    double Vt = frand_Gaussian(0.0, RTw);

    // z component
    double Vz = frand_Gaussian(0.0, RTw);

    // Unit tangent perpendicular to the normal
    double Tx = -Ny;
    double Ty =  Nx;

    // Transform local normal/tangential velocities
    // back into global x-y coordinates
    v[0] = Vn * Nx + Vt * Tx;
    v[1] = Vn * Ny + Vt * Ty;
    v[2] = Vz;
}

void SpecularScattering(double *v, double Nx, double Ny)
{
    const double normalVelocity = v[0] * Nx + v[1] * Ny;
    v[0] -= 2.0 * normalVelocity * Nx;
    v[1] -= 2.0 * normalVelocity * Ny;
    // Tangential velocity, including the z component, is unchanged.
}

void CLLScattering(double *v, double m, double wallTemperature,
                   double Nx, double Ny, double normalAccommodation,
                   double tangentialAccommodation)
{
    if (!std::isfinite(normalAccommodation) || normalAccommodation < 0.0
        || normalAccommodation > 1.0 || !std::isfinite(tangentialAccommodation)
        || tangentialAccommodation < 0.0 || tangentialAccommodation > 1.0)
        throw std::invalid_argument("CLL accommodation coefficients must be in [0, 1]");

    if (normalAccommodation == 0.0 && tangentialAccommodation == 0.0)
    {
        SpecularScattering(v, Nx, Ny);
        return;
    }

    const double thermalVariance = BOLTZMANN_CONSTANT * wallTemperature / m;
    const double incomingNormal = v[0] * Nx + v[1] * Ny;
    const double Tx = -Ny;
    const double Ty = Nx;
    const double incomingTangent = v[0] * Tx + v[1] * Ty;
    const double incomingZ = v[2];

    // Rice-distributed normal speed: a retained incident component plus two
    // independent thermal Gaussian components. The speed is always outward.
    double normalNoise1, normalNoise2;
    SampleGaussianPair(normalAccommodation * thermalVariance, normalNoise1, normalNoise2);
    const double retainedNormal = std::sqrt(1.0 - normalAccommodation)
                                  * std::abs(incomingNormal);
    const double outgoingNormal = std::hypot(retainedNormal + normalNoise1, normalNoise2);

    // Fixed orthonormal tangent directions are equivalent to SPARTA's basis
    // aligned with incident tangential velocity, since the noise is isotropic.
    double tangentNoise, zNoise;
    SampleGaussianPair(tangentialAccommodation * thermalVariance, tangentNoise, zNoise);
    const double retainedTangent = std::sqrt(1.0 - tangentialAccommodation);
    const double outgoingTangent = retainedTangent * incomingTangent + tangentNoise;
    v[0] = outgoingNormal * Nx + outgoingTangent * Tx;
    v[1] = outgoingNormal * Ny + outgoingTangent * Ty;
    v[2] = retainedTangent * incomingZ + zNoise;
}

void MoveParticle(PCL &particle, double duration)
{
    const double x0 = particle.X[0];
    const double y0 = particle.X[1];
    const double dx = duration * particle.V[0];
    const double dy = duration * particle.V[1];
    double tHit, normalX, normalY;

    if (!IntersectBox(x0, y0, dx, dy, tHit, normalX, normalY))
    {
        particle.X[0] = x0 + dx;
        particle.X[1] = y0 + dy;
        return;
    }

    const double xHit = x0 + tHit * dx;
    const double yHit = y0 + tHit * dy;
    const double vxIn = particle.V[0];

    switch (WallInteraction)
    {
        case WallModel::Specular:
            SpecularScattering(particle.V, normalX, normalY);
            break;
        case WallModel::Diffuse:
            DiffuseScattering(particle.V, MoleculeMass, Tw, normalX, normalY);
            break;
        case WallModel::CLL:
            CLLScattering(particle.V, MoleculeMass, Tw, normalX, normalY,
                          CLLNormalAccommodation, CLLTangentialAccommodation);
            break;
    }
    RelaxRotationAtWall(particle, Tw, WallInteraction == WallModel::Specular);
    RelaxVibrationAtWall(particle, Tw, WallInteraction == WallModel::Specular);
    DragImpulseTotal += Weight * MoleculeMass * (vxIn - particle.V[0]);
    ++DragCollisionCount;

    // The outgoing normal velocity keeps the rest of the trajectory
    // outside this convex box, including after a corner entry.
    const double remainingTime = duration * (1.0 - tHit);
    constexpr double epsilon = 1e-12;
    particle.X[0] = xHit + remainingTime * particle.V[0] + epsilon * normalX;
    particle.X[1] = yHit + remainingTime * particle.V[1] + epsilon * normalY;
}

void MoveParticles()
{
    for (int i = 0; i < NP; ++i)
        MoveParticle(P[i], Dt);
}
