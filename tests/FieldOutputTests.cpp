#include "Collision.h"
#include "Geometry.h"
#include "Sampling.h"
#include "SimulationState.h"

#include <array>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void Check(bool condition, const char *message)
{
    if (!condition)
    {
        std::cerr << message << '\n';
        std::exit(1);
    }
}

void CheckNear(double actual, double expected, const char *message)
{
    Check(std::abs(actual - expected) <= 1e-9 * std::max(std::abs(expected), 1e-30), message);
}

void CheckField(int rotationalDOF, bool vibrationEnabled)
{
    RotationalDOF = rotationalDOF;
    VibrationalMode = vibrationEnabled;
    VibrationalTheta = 200.0;
    NX = NY = 2;
    X1 = Y1 = 0.0;
    X2 = Y2 = 2.0;
    DZ = 0.5;
    SetupGeometry();
    MoleculeMass = BOLTZMANN_CONSTANT;
    SampleStep = 4;
    Weight = 3.0;

    std::vector<CELL> field(NX * NY);
    CELL &cell = field[0];
    cell.CountNP = 8.0;
    const double velocity[3] = {1.0, -2.0, 3.0};
    const double temperature[3] = {200.0, 300.0, 400.0};
    for (int axis = 0; axis < 3; ++axis)
    {
        cell.CountV[axis] = cell.CountNP * velocity[axis];
        cell.CountVV[axis][axis] = cell.CountNP
            * (temperature[axis] + velocity[axis] * velocity[axis]);
    }
    // Leave nonzero counters even for disabled modes to check their output is zero.
    const double meanRotation = 0.5 * (rotationalDOF > 0 ? rotationalDOF : 2)
                              * BOLTZMANN_CONSTANT * 500.0;
    const double meanVibration = BOLTZMANN_CONSTANT * VibrationalTheta
                               / std::expm1(VibrationalTheta / 700.0);
    cell.CountERot = cell.CountNP * meanRotation;
    cell.CountEVib = cell.CountNP * meanVibration;

    std::ostringstream output;
    WriteField(output, field);
    std::istringstream input(output.str());
    std::string line;
    std::getline(input, line);
    Check(line == "VARIABLES = \"X\" \"Y\" \"N\" \"Ux\" \"Uy\" \"Tx\" \"Ty\" \"T\" "
                  "\"Trot\" \"Ttotal\" \"Tvib\" \"EVib\"", "Incorrect combined field header");
    std::getline(input, line);
    Check(line == "ZONE I=2 J=2", "Incorrect field dimensions");

    for (int index = 0; index < NX * NY; ++index)
    {
        Check(static_cast<bool>(std::getline(input, line)), "Missing cell in combined field");
        std::istringstream row(line);
        std::array<double, 12> values;
        for (double &value : values)
            Check(static_cast<bool>(row >> value), "Missing column in combined field");
        std::string extra;
        Check(!(row >> extra), "Unexpected extra field column");
        CheckNear(values[0], index / NY + 0.5, "Incorrect x coordinate or row order");
        CheckNear(values[1], index % NY + 0.5, "Incorrect y coordinate or row order");
        if (index != 0)
        {
            for (int column = 2; column < 12; ++column)
                Check(values[column] == 0.0, "Empty cell must have zero field values");
            continue;
        }

        CheckNear(values[2], 12.0, "Incorrect number density");
        CheckNear(values[3], 1.0, "Incorrect x velocity");
        CheckNear(values[4], -2.0, "Incorrect y velocity");
        CheckNear(values[5], 200.0, "Incorrect x temperature");
        CheckNear(values[6], 300.0, "Incorrect y temperature");
        CheckNear(values[7], 300.0, "Incorrect translational temperature");
        CheckNear(values[8], rotationalDOF > 0 ? 500.0 : 0.0, "Incorrect rotational temperature");
        CheckNear(values[10], vibrationEnabled ? 700.0 : 0.0, "Incorrect vibrational temperature");
        CheckNear(values[11], vibrationEnabled ? meanVibration : 0.0, "Incorrect vibrational energy");

        // Check Ttotal independently by converting it back to thermal energy.
        double recoveredEnergy = 0.5 * (3 + rotationalDOF) * BOLTZMANN_CONSTANT * values[9];
        if (vibrationEnabled)
            recoveredEnergy += BOLTZMANN_CONSTANT * VibrationalTheta
                               / std::expm1(VibrationalTheta / values[9]);
        const double expectedEnergy = 1.5 * BOLTZMANN_CONSTANT * 300.0
            + (rotationalDOF > 0 ? meanRotation : 0.0)
            + (vibrationEnabled ? meanVibration : 0.0);
        CheckNear(recoveredEnergy, expectedEnergy, "Total temperature does not preserve thermal energy");
    }
    Check(!std::getline(input, line), "Unexpected extra cell in field");
}
}

int main()
{
    for (int dof : {0, 2, 3})
        for (bool vibration : {false, true})
            CheckField(dof, vibration);

    bool rejected = false;
    try
    {
        std::ostringstream output;
        WriteField(output, {});
    }
    catch (const std::invalid_argument &)
    {
        rejected = true;
    }
    Check(rejected, "Invalid global field size must be rejected");
    std::cout << "Combined field columns, temperatures, energies, disabled modes and empty cells passed.\n";
}
