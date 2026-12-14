#include "Boundary.h"
#include "Collision.h"
#include "RNG.h"
#include "SimulationState.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace {
double OpenUniform()
{
    // Exclude both endpoints: logarithms and entry times need 0 < r < 1.
    double value;
    do { value = brng(); } while (value <= 0.0 || value >= 1.0);
    return value;
}

double MeanIncomingSpeed(double inwardDrift, double thermalSpeed)
{
    // Integral of v * Normal(v; inwardDrift, thermalSpeed^2) over v > 0.
    // Multiplying by number density gives incoming molecules / area / time.
    if (thermalSpeed == 0.0)
        return std::max(inwardDrift, 0.0);

    // Extra precision reduces cancellation when the drift points out of the domain.
    const long double driftRatio = inwardDrift / thermalSpeed;
    const long double density = std::exp(-0.5L * driftRatio * driftRatio)
                              / std::sqrt(2.0L * std::numbers::pi_v<long double>);
    const long double probability = 0.5L * std::erfc(-driftRatio / std::sqrt(2.0L));
    return std::max(0.0, static_cast<double>(
        thermalSpeed * density + inwardDrift * probability));
}

double SampleIncomingNormalSpeed(double inwardDrift, double thermalSpeed)
{
    if (thermalSpeed == 0.0)
        return inwardDrift;

    // Faster molecules cross a face more often. Sample the flux distribution
    // p(v) proportional to v * exp(-(v - inwardDrift)^2 / (2 * thermalSpeed^2)),
    // with v > 0, rather than an ordinary truncated Maxwellian.
    const double driftRatio = inwardDrift / thermalSpeed;
    const double root = std::hypot(driftRatio, std::sqrt(8.0));
    const double rate = driftRatio >= 0.0
                      ? 4.0 / (root + driftRatio)
                      : 0.5 * (root - driftRatio);
    const double peak = 2.0 / rate;

    // A Gamma(shape=2, rate=rate) proposal bounds the target distribution.
    // Speeds here are divided by thermalSpeed. The target/proposal ratio is
    // proportional to exp(-(speed - peak)^2 / 2), where peak = driftRatio + rate.
    // Completing the square gives this acceptance probability. There is no
    // velocity cutoff, and the same sampler handles inward and outward drift.
    while (true)
    {
        const double speed = -(std::log(OpenUniform()) + std::log(OpenUniform())) / rate;
        const double offset = speed - peak;
        if (std::log(OpenUniform()) <= -0.5 * offset * offset)
            return thermalSpeed * speed;
    }
}

struct InjectionFace
{
    int normalAxis;
    double inwardSign;
    double position;
    double tangentStart;
    double tangentEnd;
};

InjectionFace GetInjectionFace(DomainFace face)
{
    // A rank generates particles only along its own part of the global face.
    switch (face)
    {
        case DomainFace::Left:   return {0,  1.0, X1, LocalY1, LocalY2};
        case DomainFace::Right:  return {0, -1.0, X2, LocalY1, LocalY2};
        case DomainFace::Bottom: return {1,  1.0, Y1, LocalX1, LocalX2};
        case DomainFace::Top:    return {1, -1.0, Y2, LocalX1, LocalX2};
    }
    throw std::invalid_argument("Unknown domain face");
}
}

void InjectParticlesAtBoundary(DomainFace face)
{
    const bool xFace = face == DomainFace::Left || face == DomainFace::Right;
    if ((xFace && PeriodicX) || (!xFace && PeriodicY))
        return;

    const InjectionFace boundary = GetInjectionFace(face);
    const int normalAxis = boundary.normalAxis;
    const int tangentAxis = 1 - normalAxis;
    const double drift[2] = {UxFree, UyFree};
    const double inwardDrift = boundary.inwardSign * drift[normalAxis];
    const double thermalSpeed = std::sqrt(BOLTZMANN_CONSTANT * TFree / MoleculeMass);

    // 1. Count the molecules crossing this face during one time step.
    const double area = (boundary.tangentEnd - boundary.tangentStart) * DZ;
    const double expectedCount = NFree * area * Dt
                               * MeanIncomingSpeed(inwardDrift, thermalSpeed) / Weight;
    if (expectedCount == 0.0)
        return;
    if (!std::isfinite(expectedCount) || expectedCount < 0.0 || expectedCount > MAX_PCL)
        throw std::runtime_error("Invalid or excessive boundary injection count");

    // Stochastic rounding preserves the expected flux even below one particle/step.
    int count = static_cast<int>(expectedCount);
    if (OpenUniform() < expectedCount - count)
        ++count;

    for (int i = 0; i < count; ++i)
    {
        // 2. Choose a uniform entry point on the boundary.
        PCL particle{};
        particle.X[normalAxis] = boundary.position;
        particle.X[tangentAxis] = boundary.tangentStart
            + (boundary.tangentEnd - boundary.tangentStart) * OpenUniform();

        // 3. Sample the incoming normal flux and the two thermal tangent velocities.
        particle.V[normalAxis] = boundary.inwardSign
            * SampleIncomingNormalSpeed(inwardDrift, thermalSpeed);
        const double radius = thermalSpeed * std::sqrt(-2.0 * std::log(OpenUniform()));
        const double angle = 2.0 * std::numbers::pi * OpenUniform();
        particle.V[tangentAxis] = drift[tangentAxis] + radius * std::cos(angle);
        particle.V[2] = radius * std::sin(angle);
        particle.ERot = SampleRotationalEnergy(TFree);
        particle.EVib = SampleVibrationalEnergy(TFree);

        // 4. Arrival is uniform within the step. Advance only the remaining time,
        // using the same obstacle collision handling as existing particles.
        const double remainingTime = Dt * OpenUniform();
        MoveParticle(particle, remainingTime);

        // A particle can enter one face and leave another in the same step.
        // Tangential motion may cross a periodic edge during the same step.
        if (!ApplyDomainBoundaries(particle))
            continue;

        if (NP == MAX_PCL)
            throw std::runtime_error("Particle array capacity exceeded during boundary injection");
        P[NP++] = particle;
    }
}
