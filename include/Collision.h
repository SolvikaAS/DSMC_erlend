#pragma once
#include "Particle.h"

// Continuous rotation: 0 (monatomic), 2 (linear), or 3 (nonlinear) DOF.
extern int RotationalDOF;
// Pair redistribution probability = 1/Z per accepted collision, Z >= 1.
extern double RotationalCollisionNumber;
// Probability of thermalizing rotation at a diffuse/CLL wall; specular retains it.
extern double RotationalWallAccommodation;
double SampleRotationalEnergy(double temperature);
void RelaxRotationAtWall(PCL &particle, double temperature, bool specular);

// One quantized harmonic oscillator: energy = level * kB * theta.
extern bool VibrationalMode;
extern double VibrationalTheta; // Characteristic vibrational temperature [K].
extern double VibrationalCollisionNumber; // Per-particle exchange probability = 1/Z.
extern double VibrationalWallAccommodation;
double SampleVibrationalEnergy(double temperature);
double MeanVibrationalEnergy(double temperature);
double VibrationalTemperature(double meanEnergy);
double VibrationalHeatCapacity(double temperature); // In units of kB.
double EquilibriumTemperature(double thermalEnergy); // Energy per molecule [J].
void RelaxVibrationAtWall(PCL &particle, double temperature, bool specular);

void LarsenBorgnakkeCollision(PCL &first, PCL &second, double relativeSpeed);

// Binary collision selection and scattering.
void ElasticCollision(double *V1, double *V2, double Cr);
int BinaryCollisionsInCell(double CellVolume, int NPC, int *IPC);
int CollideParticles();
