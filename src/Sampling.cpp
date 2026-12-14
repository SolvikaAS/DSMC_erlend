#include "Sampling.h"
#include <iostream>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <ostream>
#include <stdexcept>

#include "SimulationState.h"
#include "Boundary.h"
#include "Collision.h"

#define sqr3( V ) ( V[0] * V[0] + V[1] * V[1] + V[2] * V[2] )

void Sampling () ////////////////////////////////////////////////////////////////////////////
        {

                SampleStep++;
                SampleTime += Dt;
                for ( int k = 0; k < LocalNX; k++ )
                        for ( int l = 0; l < LocalNY; l++ )
                                for ( int i = 0; i < NPC[k][l]; i++ ) {
                                        C[k][l].CountNP += 1.0;
                                        C[k][l].CountERot += P[IPC[k][l][i]].ERot;
                                        C[k][l].CountEVib += P[IPC[k][l][i]].EVib;
                                        double V2 = sqr3 ( P[IPC[k][l][i]].V );
                                        for ( int m = 0; m < 3; m++ ) {
                                                C[k][l].CountV[m] += P[IPC[k][l][i]].V[m];
                                                C[k][l].CountV2V[m] += V2 * P[IPC[k][l][i]].V[m];
                                                for ( int n = 0; n < 3; n++ )
                                                        C[k][l].CountVV[m][n] += P[IPC[k][l][i]].V[m] * P[IPC[k][l][i]].V[n];
                                        }
                        }
        }




void WriteField(std::ostream &output, const std::vector<CELL> &globalField)
{
    if (globalField.size() != static_cast<size_t>(NX * NY))
        throw std::invalid_argument("Global field size does not match NX * NY");

    // Keep the original eight columns first, then append the internal-mode fields.
    output << std::scientific << std::setprecision(10)
           << "VARIABLES = \"X\" \"Y\" \"N\" \"Ux\" \"Uy\" "
           << "\"Tx\" \"Ty\" \"T\" \"Trot\" \"Ttotal\" \"Tvib\" \"EVib\"\n"
           << "ZONE I=" << NX << " J=" << NY << '\n';

    for (int k = 0; k < NX; ++k)
    {
        for (int l = 0; l < NY; ++l)
        {
            const CELL &cell = globalField[k * NY + l];
            const double x = X1 + (k + 0.5) * DX;
            const double y = Y1 + (l + 0.5) * DY;
            const double density = SampleStep > 0
                ? Weight * cell.CountNP / (SampleStep * DV) : 0.0;

            double velocity[3] = {};
            double temperature[3] = {};
            double meanRotation = 0.0;
            double meanVibration = 0.0;
            if (cell.CountNP > 0.0)
            {
                for (int axis = 0; axis < 3; ++axis)
                {
                    velocity[axis] = cell.CountV[axis] / cell.CountNP;
                    temperature[axis] = MoleculeMass / BOLTZMANN_CONSTANT
                        * (cell.CountVV[axis][axis] / cell.CountNP
                           - velocity[axis] * velocity[axis]);
                }
                if (RotationalDOF > 0)
                    meanRotation = cell.CountERot / cell.CountNP;
                if (VibrationalMode)
                    meanVibration = cell.CountEVib / cell.CountNP;
            }

            const double translationalTemperature =
                (temperature[0] + temperature[1] + temperature[2]) / 3.0;
            const double rotationalTemperature = RotationalDOF > 0
                ? 2.0 * meanRotation / (RotationalDOF * BOLTZMANN_CONSTANT) : 0.0;
            const double vibrationalTemperature = VibrationalTemperature(meanVibration);
            const double thermalEnergy = 1.5 * BOLTZMANN_CONSTANT * translationalTemperature
                                       + meanRotation + meanVibration;
            const double totalTemperature = EquilibriumTemperature(thermalEnergy);

            output << x << ' ' << y << ' ' << density << ' '
                   << velocity[0] << ' ' << velocity[1] << ' '
                   << temperature[0] << ' ' << temperature[1] << ' '
                   << translationalTemperature << ' ' << rotationalTemperature << ' '
                   << totalTemperature << ' ' << vibrationalTemperature << ' '
                   << meanVibration << '\n';
        }
    }
}


void Printing(
    const std::vector<CELL> &GlobalField
)
{
    if (MPIRank != 0)
    {
        return;
    }


    if (
        GlobalField.size()
        != static_cast<size_t>(NX * NY)
    )
    {
        std::cerr
            << "ERROR: GlobalField has wrong size\n"
            << "Expected = "
            << NX * NY
            << '\n'
            << "Received = "
            << GlobalField.size()
            << '\n';

        return;
    }


    const std::filesystem::path outputDirectory =
        std::filesystem::path(DSMC_RESULTS_DIRECTORY) / WallModelName();
    const auto outputFile = outputDirectory / "DSMC2D_Field.plt";

    std::error_code directoryError;
    std::filesystem::create_directories(outputDirectory, directoryError);
    if (directoryError)
    {
        std::cerr << "ERROR: Could not create results directory: "
                  << directoryError.message() << '\n';
        return;
    }

    std::ofstream field(outputFile);
    if (!field)
    {
        std::cerr << "ERROR: Could not open " << outputFile.string() << '\n';
        return;
    }
    WriteField(field, GlobalField);
    field.close();
    if (!field)
    {
        std::cerr << "ERROR: Could not finish writing " << outputFile.string() << '\n';
        return;
    }

    // Keep the plotting geometry with the field rather than duplicating it
    // in Python settings. The field keeps its two-line header structure.
    const auto metadataFile = outputDirectory / "DSMC2D_Field.json";
    std::ofstream metadata(metadataFile);
    metadata << std::setprecision(17)
             << "{\n  \"obstacle\": {\"type\": \"box\", \"center\": ["
             << BoxX << ", " << BoxY << "], \"width\": " << BoxWidth
             << ", \"height\": " << BoxHeight << "},\n"
             << "  \"angle_of_attack_degrees\": " << AttackAngle << ",\n"
             << "  \"wall_model\": \"" << WallModelName() << "\",\n"
             << "  \"boundaries\": {\"x\": \"" << (PeriodicX ? "periodic" : "open")
             << "\", \"y\": \"" << (PeriodicY ? "periodic" : "open") << "\"},\n"
             << "  \"freestream\": {\"number_density\": " << NFree
             << ", \"temperature\": " << TFree << ", \"mach\": " << MaFree
             << ", \"gamma\": " << HeatCapacityRatio << ", \"speed\": " << UFree
             << ", \"molar_mass\": " << MolarMass << "},\n"
             << "  \"grid\": {\"nx\": " << NX << ", \"ny\": " << NY
             << ", \"bounds\": [" << X1 << ", " << X2 << ", " << Y1 << ", " << Y2
             << "], \"thickness\": " << DZ << "},\n"
             << "  \"sampling\": {\"dt\": " << Dt << ", \"steps\": " << NStep
             << ", \"first_step\": " << FirstSamplingStep << ", \"period\": "
             << SamplingPeriod << ", \"particles_per_cell\": " << NPCFree << "},\n"
             << "  \"collision_model\": {\"reference_diameter\": " << DRef
             << ", \"viscosity_index\": " << ViscosityIndex
             << ", \"reference_temperature\": " << Tref << "},\n"
             << "  \"rotation\": {\"degrees_of_freedom\": " << RotationalDOF
             << ", \"pair_collision_number\": " << RotationalCollisionNumber
             << ", \"wall_accommodation\": " << RotationalWallAccommodation << "},\n"
             << "  \"vibration\": {\"enabled\": " << (VibrationalMode ? "true" : "false")
             << ", \"theta\": " << VibrationalTheta
             << ", \"collision_number\": " << VibrationalCollisionNumber
             << ", \"wall_accommodation\": " << VibrationalWallAccommodation << "},\n"
             << "  \"wall_temperature\": " << Tw;
    if (WallInteraction == WallModel::CLL)
        metadata << ",\n  \"cll_accommodation\": {\"normal\": " << CLLNormalAccommodation
                 << ", \"tangential\": " << CLLTangentialAccommodation << "}";
    metadata << "\n}\n";
    metadata.close();
    if (!metadata)
    {
        std::cerr << "ERROR: Could not write " << metadataFile.string() << '\n';
        return;
    }

    std::cout
        << "Global field written to "
        << outputFile.string() << '\n';
}
