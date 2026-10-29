#pragma once

#include "Constants.h"

// Two position components and three velocity components per particle.
typedef struct pcl {
    double X[DIM];
    double V[3];
    double ERot = 0.0; // Rotational energy per molecule [J]; translation is stored in V.
    double EVib = 0.0; // Vibrational energy above the ground state [J].
} PCL;
