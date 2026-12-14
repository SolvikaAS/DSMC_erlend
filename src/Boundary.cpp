#include "Boundary.h"
#include <algorithm>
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
double WrapCoordinate(double position, double lower, double upper)
{
    if (position >= lower && position < upper)
        return position;

    // Modulo handles overshoots of any number of domain lengths.
    const double length = upper - lower;
    double offset = std::fmod(position - lower, length);
    if (offset < 0.0)
        offset += length;
    const double wrapped = lower + offset;
    // Rounding can produce upper for a tiny negative overshoot; upper == lower
    // on the periodic domain, and ownership always uses [lower, upper).
    return wrapped < upper ? wrapped : lower;
}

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

bool ApplyDomainBoundaries(PCL &particle)
{
    if (PeriodicX)
        particle.X[0] = WrapCoordinate(particle.X[0], X1, X2);
    else if (particle.X[0] <= X1 || particle.X[0] >= X2)
        return false;

    if (PeriodicY)
        particle.X[1] = WrapCoordinate(particle.X[1], Y1, Y2);
    else if (particle.X[1] <= Y1 || particle.X[1] >= Y2)
        return false;

    return true;
}

void BoundaryConditions()
{
    // Periodic faces wrap particles without changing velocity or internal energy.
    // Open faces absorb outgoing particles; reuse their slots for new arrivals.
    for (int i = 0; i < NP;)
    {
        if (!ApplyDomainBoundaries(P[i]))
            P[i] = P[--NP];
        else
            ++i;
    }

    // Only ranks on a physical boundary supply incoming freestream particles.
    // Internal MPI faces transfer existing particles in ExchangeParticles().
    if (!PeriodicX && LeftRank == MPI_PROC_NULL)
        InjectParticlesAtBoundary(DomainFace::Left);
    if (!PeriodicX && RightRank == MPI_PROC_NULL)
        InjectParticlesAtBoundary(DomainFace::Right);
    if (!PeriodicY && BottomRank == MPI_PROC_NULL)
        InjectParticlesAtBoundary(DomainFace::Bottom);
    if (!PeriodicY && TopRank == MPI_PROC_NULL)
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
    const bool periodic[2] = {PeriodicX, PeriodicY};
    const double lower[2] = {X1, Y1};
    const double upper[2] = {X2, Y2};
    double remainingTime = duration;

    while (remainingTime > 0.0)
    {
        // Follow the path up to the next periodic edge, or the end of the step.
        double flightTime = remainingTime;
        int crossingAxis = -1;
        for (int axis = 0; axis < 2; ++axis)
        {
            if (!periodic[axis] || particle.V[axis] == 0.0)
                continue;
            const double edge = particle.V[axis] > 0.0 ? upper[axis] : lower[axis];
            // A simultaneous corner crossing may round just beyond the second
            // edge. Treat that as an immediate crossing on the next iteration.
            const double crossingTime = std::max(0.0, (edge - particle.X[axis]) / particle.V[axis]);
            if (crossingTime <= flightTime)
            {
                flightTime = crossingTime;
                crossingAxis = axis;
            }
        }

        const double dx = flightTime * particle.V[0];
        const double dy = flightTime * particle.V[1];
        double hitFraction, normalX, normalY;
        if (IntersectBox(particle.X[0], particle.X[1], dx, dy,
                         hitFraction, normalX, normalY))
        {
            // A wall impact happens before the edge crossing. Scatter, then
            // recompute the next crossing using the new velocity.
            particle.X[0] += hitFraction * dx;
            particle.X[1] += hitFraction * dy;
            remainingTime -= hitFraction * flightTime;
            const double incomingXVelocity = particle.V[0];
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
            DragImpulseTotal += Weight * MoleculeMass * (incomingXVelocity - particle.V[0]);
            ++DragCollisionCount;
            constexpr double epsilon = 1e-12;
            particle.X[0] += epsilon * normalX;
            particle.X[1] += epsilon * normalY;
            continue;
        }

        particle.X[0] += dx;
        particle.X[1] += dy;
        remainingTime -= flightTime;
        if (crossingAxis < 0)
            break;

        // Reappear on the opposite face and continue the remaining trajectory.
        particle.X[crossingAxis] = particle.V[crossingAxis] > 0.0
            ? lower[crossingAxis] : upper[crossingAxis];
    }

    // An exact upper-face landing must be canonical before MPI ownership checks.
    ApplyDomainBoundaries(particle);
}

void MoveParticles()
{
    for (int i = 0; i < NP; ++i)
        MoveParticle(P[i], Dt);
}
