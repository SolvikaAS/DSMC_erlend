#include "Boundary.h"
#include "Collision.h"
#include "Initialization.h"
#include "MPIManager.h"
#include "RNG.h"
#include "Sampling.h"
#include "SimulationState.h"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace {
void Check(bool condition, const char *message)
{
    if (!condition) {
        std::cerr << message << '\n';
        std::exit(1);
    }
}

double RelativeSpeed(const PCL &first, const PCL &second)
{
    double speedSquared = 0.0;
    for (int axis = 0; axis < 3; ++axis)
        speedSquared += std::pow(first.V[axis] - second.V[axis], 2);
    return std::sqrt(speedSquared);
}

double TotalEnergy(const PCL &particle)
{
    double energy = particle.ERot + particle.EVib;
    for (double velocity : particle.V)
        energy += 0.5 * MoleculeMass * velocity * velocity;
    return energy;
}

void CheckThermalSampling()
{
    const double temperature = 5000.0;
    const double quantum = BOLTZMANN_CONSTANT * VibrationalTheta;
    const double meanLevel = 1.0 / std::expm1(VibrationalTheta / temperature);
    const int samples = 100000;
    double sum = 0.0;
    int groundStates = 0;
    for (int sample = 0; sample < samples; ++sample) {
        const double level = SampleVibrationalEnergy(temperature) / quantum;
        Check(std::abs(level - std::round(level)) < 1e-12, "Thermal energy is not quantized");
        sum += level;
        if (level == 0.0) ++groundStates;
    }
    const double tolerance = 6.0 * std::sqrt(meanLevel * (1.0 + meanLevel) / samples);
    Check(std::abs(sum / samples - meanLevel) < tolerance, "Incorrect mean vibrational population");
    const double groundProbability = 1.0 - std::exp(-VibrationalTheta / temperature);
    Check(std::abs(double(groundStates) / samples - groundProbability) < 0.01,
          "Incorrect ground-state population");
    Check(SampleVibrationalEnergy(0.0) == 0.0, "Zero temperature must give ground state");
    Check(VibrationalHeatCapacity(200.0) < 1e-3, "Cold vibration should be frozen");
    Check(std::abs(VibrationalHeatCapacity(1e6) - 1.0) < 1e-4,
          "High-temperature oscillator heat capacity should approach kB");
    for (double value : {200.0, 1000.0, 5000.0, 20000.0}) {
        Check(std::abs(VibrationalTemperature(MeanVibrationalEnergy(value)) / value - 1.0) < 1e-12,
              "Vibrational energy-temperature conversion failed");
        const double energy = 2.5 * BOLTZMANN_CONSTANT * value + MeanVibrationalEnergy(value);
        Check(std::abs(EquilibriumTemperature(energy) / value - 1.0) < 1e-12,
              "Total equilibrium temperature conversion failed");
    }
}

void CheckCollisionPartition(double viscosityIndex)
{
    ViscosityIndex = viscosityIndex;
    RotationalDOF = 0;
    VibrationalCollisionNumber = 1.0;
    const double quantum = BOLTZMANN_CONSTANT * VibrationalTheta;
    const double relativeSpeed = std::sqrt(4.0 * 5.25 * quantum / MoleculeMass);
    const int samples = 60000;
    double sum = 0.0;
    for (int sample = 0; sample < samples; ++sample) {
        PCL first = {{0, 0}, {20 + relativeSpeed / 2, -5, 2}, quantum, quantum};
        PCL second = {{0, 0}, {20 - relativeSpeed / 2, -5, 2}, quantum, 2 * quantum};
        const double before = TotalEnergy(first) + TotalEnergy(second);
        LarsenBorgnakkeCollision(first, second, relativeSpeed);
        Check(std::abs(TotalEnergy(first) + TotalEnergy(second) - before) < 1e-13 * before,
              "Vibrational collision lost energy");
        Check(std::abs(first.V[0] + second.V[0] - 40) < 1e-11
              && std::abs(first.V[1] + second.V[1] + 10) < 1e-11
              && std::abs(first.V[2] + second.V[2] - 4) < 1e-11,
              "Vibrational collision lost momentum");
        for (const PCL &particle : {first, second}) {
            const double level = particle.EVib / quantum;
            Check(level >= 0 && std::abs(level - std::round(level)) < 1e-12,
                  "Collision produced an invalid quantum level");
        }
        sum += first.EVib / quantum;
    }
    // The first oscillator samples a pool of 5.25 translational + 1 vibrational quantum.
    double weightSum = 0.0, expectedSum = 0.0;
    for (int level = 0; level <= 6; ++level) {
        const double weight = std::pow(1.0 - level / 6.25, 1.5 - viscosityIndex);
        weightSum += weight;
        expectedSum += level * weight;
    }
    Check(std::abs(sum / samples - expectedSum / weightSum) < 0.04,
          "Incorrect discrete VHS partition probabilities");

    // Below the first quantum, ground-state molecules cannot be excited.
    PCL first = {{0, 0}, {1, 0, 0}}, second = {{0, 0}, {-1, 0, 0}};
    LarsenBorgnakkeCollision(first, second, 2.0);
    Check(first.EVib == 0 && second.EVib == 0, "Excitation below the quantum threshold");
    PCL zeroFirst{}, zeroSecond{};
    LarsenBorgnakkeCollision(zeroFirst, zeroSecond, 0.0);
    Check(TotalEnergy(zeroFirst) == 0 && TotalEnergy(zeroSecond) == 0,
          "Zero-energy collision changed energy");
    RotationalDOF = 2;
}

void CheckClosedGas()
{
    ViscosityIndex = 0.74;
    Omega = 2 * ViscosityIndex - 1;
    RotationalCollisionNumber = VibrationalCollisionNumber = 1.0;
    TFree = 5000.0;
    SigmaRef = Weight = 1.0;
    CrRef = std::sqrt(TFree);
    Dt = 0.00005;
    const int count = 600;
    int indices[count];
    double initialEnergy = 0.0, momentum[3] = {};
    for (int index = 0; index < count; ++index) {
        indices[index] = index;
        for (double &velocity : P[index].V)
            velocity = std::sqrt(-2 * TFree * std::log(1 - brng()))
                       * std::cos(2 * std::acos(-1) * brng());
        P[index].ERot = P[index].EVib = 0.0;
        initialEnergy += TotalEnergy(P[index]);
        for (int axis = 0; axis < 3; ++axis) momentum[axis] += P[index].V[axis];
    }
    double bulkEnergy = 0.0;
    for (double velocity : momentum)
        bulkEnergy += 0.5 * MoleculeMass * velocity * velocity / count;
    const double equilibrium = EquilibriumTemperature((initialEnergy - bulkEnergy) / count);
    double sumTranslation = 0.0, sumRotation = 0.0, sumVibration = 0.0;
    for (int step = 0; step < 500; ++step) {
        BinaryCollisionsInCell(1.0, count, indices);
        if (step >= 300) {
            double rotation = 0.0, vibration = 0.0, total = 0.0;
            for (int index = 0; index < count; ++index) {
                rotation += P[index].ERot;
                vibration += P[index].EVib;
                total += TotalEnergy(P[index]);
            }
            sumRotation += rotation;
            sumVibration += vibration;
            sumTranslation += total - rotation - vibration - bulkEnergy;
        }
    }
    const double translationalTemperature = sumTranslation / (200 * count * 1.5 * BOLTZMANN_CONSTANT);
    const double rotationalTemperature = sumRotation / (200 * count * BOLTZMANN_CONSTANT);
    const double vibrationalTemperature = VibrationalTemperature(sumVibration / (200 * count));
    Check(std::abs(translationalTemperature / equilibrium - 1) < 0.04, "Translation did not equilibrate");
    Check(std::abs(rotationalTemperature / equilibrium - 1) < 0.04, "Rotation did not equilibrate");
    Check(std::abs(vibrationalTemperature / equilibrium - 1) < 0.04, "Vibration did not equilibrate");
    double finalEnergy = 0.0;
    for (int index = 0; index < count; ++index) finalEnergy += TotalEnergy(P[index]);
    Check(std::abs(finalEnergy / initialEnergy - 1) < 1e-11, "Closed gas lost total energy");
}

void CheckParticleLifecycle()
{
    TFree = 5000.0;
    Setup();
    const double gamma = UFree * UFree * MoleculeMass
                         / (MaFree * MaFree * BOLTZMANN_CONSTANT * TFree);
    Check(std::abs(gamma - 1.4) < 1e-12, "Mach conversion must use the configured gamma=1.4");
    Weight = 1.0;
    NP = 0;
    GenerateNewParticles(10, 10, 11, 11, 3000 / DZ, 0, 0, TFree, 0);
    double energy = 0.0;
    for (int index = 0; index < NP; ++index) energy += P[index].EVib;
    Check(std::abs(energy / NP / MeanVibrationalEnergy(TFree) - 1.0) < 0.1,
          "Injected particles have wrong vibrational energy");

    PCL particle{};
    particle.EVib = BOLTZMANN_CONSTANT * VibrationalTheta;
    RelaxVibrationAtWall(particle, 0.0, true);
    Check(particle.EVib > 0, "Specular wall changed vibration");
    VibrationalWallAccommodation = 0.0;
    RelaxVibrationAtWall(particle, 0.0, false);
    Check(particle.EVib > 0, "Nonaccommodating wall changed vibration");
    VibrationalWallAccommodation = 1.0;
    RelaxVibrationAtWall(particle, 0.0, false);
    Check(particle.EVib == 0, "Accommodating wall did not sample vibration");

    CreateMPIParticleType();
    CreateMPICellType();
    PCL sent[2] = {}, received[2] = {};
    sent[0].EVib = 2 * BOLTZMANN_CONSTANT * VibrationalTheta;
    sent[1].EVib = 3 * BOLTZMANN_CONSTANT * VibrationalTheta;
    sent[1].ERot = 1e-21;
    MPI_Sendrecv(sent, 2, MPI_PCL, 0, 0, received, 2, MPI_PCL, 0, 0,
                 MPI_COMM_SELF, MPI_STATUS_IGNORE);
    Check(received[0].EVib == sent[0].EVib && received[1].EVib == sent[1].EVib
          && received[1].ERot == sent[1].ERot, "MPI lost internal particle energies");
    CELL cells[2] = {}, receivedCells[2] = {};
    cells[0].CountEVib = 12;
    cells[1].CountEVib = 24;
    cells[1].CountERot = 6;
    MPI_Sendrecv(cells, 2, MPI_CELL, 0, 1, receivedCells, 2, MPI_CELL, 0, 1,
                 MPI_COMM_SELF, MPI_STATUS_IGNORE);
    Check(receivedCells[0].CountEVib == 12 && receivedCells[1].CountEVib == 24
          && receivedCells[1].CountERot == 6, "MPI lost internal cell moments");
    LocalNX = LocalNY = 1;
    NPC[0][0] = 1;
    IPC[0][0][0] = 0;
    C[0][0] = {};
    Sampling();
    Check(C[0][0].CountEVib == P[0].EVib, "Sampling lost vibrational energy");
    MPI_Type_free(&MPI_PCL);
    MPI_Type_free(&MPI_CELL);

    VibrationalMode = false;
    NP = 0;
    GenerateNewParticles(10, 10, 11, 11, 3000 / DZ, 0, 0, TFree, 1);
    for (int index = 0; index < NP; ++index)
        Check(P[index].EVib == 0, "Disabled vibration retained reused particle energy");
}
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    VibrationalMode = true; // Test the vibrational model independently of the run setting.
    SetSeed(12345, 67890);
    MoleculeMass = BOLTZMANN_CONSTANT;
    CheckThermalSampling();
    for (double viscosityIndex : {0.5, 0.74, 1.0}) CheckCollisionPartition(viscosityIndex);
    CheckClosedGas();
    CheckParticleLifecycle();
    MPI_Finalize();
    std::cout << "Vibration sampling, conservation, quantization, equilibrium, walls, sampling and MPI passed.\n";
}
