#pragma once
#include "Particle.h"

// Continuous rotation: 0 (monatomic), 2 (linear), or 3 (nonlinear) DOF.
extern int RotationalDOF;
// Pair redistribution probability = 1/Z per accepted collision, Z >= 1.
extern double RotationalCollisionNumber;
// Probability of thermalizing rotation at a diffuse/CLL wall; specular retains it.
extern double RotationalWallAccommodation;
void ValidateRotationalParameters();
double SampleRotationalEnergy(double temperature);
void RelaxRotationAtWall(PCL &particle, double temperature, bool specular);
void LarsenBorgnakkeCollision(PCL &first, PCL &second, double relativeSpeed);

// Binary collision selection and scattering.
void ElasticCollision(double *V1, double *V2, double Cr);
int BinaryCollisionsInCell(double CellVolume, int NPC, int *IPC);
int CollideParticles();
