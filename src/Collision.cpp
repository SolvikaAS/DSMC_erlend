#include "Collision.h"
#include <cmath>
#include <stdexcept>

#include "SimulationState.h"
#include "RNG.h"

int RotationalDOF = 2; // N2: linear diatomic molecule
double RotationalCollisionNumber = 5.0;
double RotationalWallAccommodation = 1.0;

void ValidateRotationalParameters()
{
    if (RotationalDOF != 0 && RotationalDOF != 2 && RotationalDOF != 3)
        throw std::invalid_argument("RotationalDOF must be 0, 2, or 3");
    if (!std::isfinite(RotationalCollisionNumber) || RotationalCollisionNumber < 1.0)
        throw std::invalid_argument("RotationalCollisionNumber must be finite and >= 1");
    if (!std::isfinite(RotationalWallAccommodation) || RotationalWallAccommodation < 0.0
        || RotationalWallAccommodation > 1.0)
        throw std::invalid_argument("RotationalWallAccommodation must be in [0, 1]");
    if (RotationalDOF > 0 && (!std::isfinite(ViscosityIndex)
        || ViscosityIndex < 0.5 || ViscosityIndex > 1.0))
        throw std::invalid_argument("Rotational VHS model requires ViscosityIndex in [0.5, 1]");
}

double SampleRotationalEnergy(double temperature)
{
    if (RotationalDOF == 0 || temperature == 0.0) return 0.0;
    return BOLTZMANN_CONSTANT * temperature * frand_Gamma(0.5 * RotationalDOF);
}

void RelaxRotationAtWall(PCL &particle, double temperature, bool specular)
{
    if (RotationalDOF == 0 || specular || RotationalWallAccommodation == 0.0) return;
    if (RotationalWallAccommodation == 1.0 || brng() < RotationalWallAccommodation)
        particle.ERot = SampleRotationalEnergy(temperature);
}

void LarsenBorgnakkeCollision(PCL &first, PCL &second, double relativeSpeed)
{
    if (RotationalDOF > 0 && (RotationalCollisionNumber == 1.0
        || brng() < 1.0 / RotationalCollisionNumber))
    {
        // Equal-mass relative kinetic energy: (1/2)*(m/2)*g^2.
        const double pool = 0.25 * MoleculeMass * relativeSpeed * relativeSpeed
                            + first.ERot + second.ERot;
        // Collision-weighted VHS translational shape, using the viscosity
        // exponent (Omega elsewhere is 2*ViscosityIndex-1).
        const double translation = frand_Gamma(2.5 - ViscosityIndex);
        const double rotation1 = frand_Gamma(0.5 * RotationalDOF);
        const double rotation2 = frand_Gamma(0.5 * RotationalDOF);
        const double total = translation + rotation1 + rotation2;
        // Dirichlet partition of the shared energy pool. Use a remainder to
        // preserve energy without subtracting nearly equal kinetic energies.
        const double translationalEnergy = pool * translation / total;
        const double rotationalEnergy = pool - translationalEnergy;
        first.ERot = rotationalEnergy * rotation1 / (rotation1 + rotation2);
        second.ERot = rotationalEnergy - first.ERot;
        relativeSpeed = std::sqrt(4.0 * translationalEnergy / MoleculeMass);
    }
    ElasticCollision(first.V, second.V, relativeSpeed);
}

void ElasticCollision ( double *V1, double *V2, double Cr){
	double N[3];
	v3rand_isotropic (N);
	Cr *=0.5;
	double VC[3] = {0.5*(V2[0]+V1[0]),0.5*(V2[1]+V1[1]),0.5*(V2[2]+V1[2])};
	double VCr[3] = {Cr*N[0],Cr*N[1],Cr*N[2]};
	V1[0]=VC[0]+VCr[0];
	V1[1]=VC[1]+VCr[1];
	V1[2]=VC[2]+VCr[2];
	V2[0]=VC[0]-VCr[0];
	V2[1]=VC[1]-VCr[1];
	V2[2]=VC[2]-VCr[2];
}

int BinaryCollisionsInCell (double CellVolume,int NPC,int *IPC){
	if (NPC<2)return 0;
	double SCMax = 9.0*SigmaRef*sqrt(BOLTZMANN_CONSTANT*TFree/MoleculeMass);
	double Npair = 0.5*NPC*(NPC-1)*Weight*SCMax*Dt/CellVolume;
	int NN=int (Npair);
	double N1= Npair-NN;
	NN =(brng()<N1)?NN+1:NN;
	int i,j;
	int NC=0;
	for (int k=0; k<NN;k++){
		i = irand_uniform(NPC);
		do{j = irand_uniform(NPC);}while (j==i);
		i = IPC[i];
		j = IPC[j];
		double VCr[3] = {P[j].V[0]-P[i].V[0],P[j].V[1]-P[i].V[1],P[j].V[2]-P[i].V[2]};
		double Cr = sqrt(VCr[0]*VCr[0]+VCr[1]*VCr[1]+VCr[2]*VCr[2]);
		if (Cr == 0.0) continue; // Avoid the VHS cross-section singularity.
		double Sigma = SigmaRef*pow(CrRef/Cr, Omega);
		if ( brng()<Sigma*Cr/SCMax){
			LarsenBorgnakkeCollision(P[i], P[j], Cr);
			NC++;
		}
	}
	return NC;
}
int CollideParticles () ////////////////////////////////////////////////////////////////////
        {
        int     NC = 0; // Counter of collisions
                for ( int k = 0; k < LocalNX; k++ )
                        for ( int l = 0; l < LocalNY; l++ ) { // Sampling of collisions in particle (i,j)
                                int NCC = BinaryCollisionsInCell ( DV, NPC[k][l], IPC[k][l] ); // NCC is the number of collisions sampled in the current cell
                                NC += NCC;
                                // Here we update CountNC in the cell for fure calculations of the mean free time and path, if necessary
                                if ( SamplingMode == 1 ) C[k][l].CountNC += NCC;
                        }
                return NC; // NC is the total number of real collsions sampled during the time step
}
