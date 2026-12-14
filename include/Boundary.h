#pragma once

#include "Particle.h"

enum class WallModel { Diffuse, Specular, CLL };
extern WallModel WallInteraction;
// SPARTA convention: normal and tangential energy accommodation in [0, 1].
extern double CLLNormalAccommodation;
extern double CLLTangentialAccommodation;
const char *WallModelName();

// Uniform initial population inside a rectangle (not boundary injection).
void GenerateNewParticles(double minX, double minY, double maxX, double maxY,
                          double numberDensity, double driftX, double driftY,
                          double temperature);

enum class DomainFace { Left, Right, Bottom, Top };

// Add the incoming freestream flux through this rank's portion of an open face.
void InjectParticlesAtBoundary(DomainFace face);
// Wrap periodic coordinates; return false if the particle left an open face.
bool ApplyDomainBoundaries(PCL &particle);
void BoundaryConditions();
void DiffuseScattering(double *v, double m, double Tw, double Nx, double Ny);
// Stationary wall with an outward unit normal: reverse normal velocity only.
void SpecularScattering(double *v, double Nx, double Ny);
void CLLScattering(double *v, double m, double wallTemperature,
                   double Nx, double Ny, double normalAccommodation,
                   double tangentialAccommodation);
// Advance one particle, including any collision with the solid obstacle.
void MoveParticle(PCL &particle, double duration);
void MoveParticles();
