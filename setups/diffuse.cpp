// Recreate results/archive/diffuse/DSMC2D_Field.json with the current solver.
#include "Boundary.h"
#include "Collision.h"
#include "Geometry.h"
#include "Simulation.h"
#include "SimulationState.h"

int main(int argc, char **argv)
{
    WallInteraction = WallModel::Diffuse;
    RotationalDOF = 0;
    VibrationalMode = false;

    MolarMass = 0.040;
    HeatCapacityRatio = 5.0 / 3.0; // Recovered from the pre-rotation solver.
    MaFree = 4.0;
    NFree = 1e17;
    TFree = 200.0;
    AttackAngle = 0.0;
    Tw = 300.0;
    DRef = 4.17e-10;
    ViscosityIndex = 0.81;
    Tref = 273.0;

    X1 = Y1 = -20.0;
    X2 = Y2 = 20.0;
    NX = NY = 100;
    PeriodicX = PeriodicY = false;
    DZ = 0.1;
    BoxX = BoxY = 0.0;
    BoxWidth = BoxHeight = 4.0;

    Dt = 1e-5;
    NStep = 100000;
    FirstSamplingStep = 10000;
    SamplingPeriod = 1;
    NPCFree = 10.0;

    return RunSimulation(argc, argv);
}
