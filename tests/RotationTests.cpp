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
#include <limits>
#include <stdexcept>

namespace {
void Check(bool ok, const char *message) {
    if (!ok) { std::cerr << message << '\n'; std::exit(1); }
}
double Speed(const PCL &a, const PCL &b) {
    double g2=0;
    for (int m=0; m<3; ++m) g2 += std::pow(a.V[m]-b.V[m],2);
    return std::sqrt(g2);
}
double Energy(const PCL &a) {
    double e=a.ERot;
    for (double v:a.V) e += 0.5*MoleculeMass*v*v;
    return e;
}
void CheckPartition(int dof, double omega) {
    RotationalDOF=dof;
    ViscosityIndex=omega;
    RotationalCollisionNumber=1;
    const double shape=2.5-omega, r=0.5*dof, total=shape+2*r;
    double mean=0, second=0, meanRot1=0;
    constexpr int samples=60000;
    for (int i=0; i<samples; ++i) {
        PCL a={{0,0},{3,4,-2},2*BOLTZMANN_CONSTANT};
        PCL b={{0,0},{-1,2,6},5*BOLTZMANN_CONSTANT};
        const double before=Energy(a)+Energy(b);
        const double pool=0.25*MoleculeMass*std::pow(Speed(a,b),2)+a.ERot+b.ERot;
        double momentum[3];
        for (int m=0;m<3;++m) momentum[m]=a.V[m]+b.V[m];
        LarsenBorgnakkeCollision(a,b,Speed(a,b));
        Check(std::abs(Energy(a)+Energy(b)-before)<1e-13*before,"LB energy conservation failed");
        for (int m=0;m<3;++m)
            Check(std::abs(a.V[m]+b.V[m]-momentum[m])<1e-12,"LB momentum conservation failed");
        Check(a.ERot>=0 && b.ERot>=0,"Negative rotational energy");
        double fraction=0.25*MoleculeMass*std::pow(Speed(a,b),2)/pool;
        mean+=fraction; second+=fraction*fraction; meanRot1+=a.ERot/pool;
    }
    Check(std::abs(mean/samples-shape/total)<0.005,"Wrong VHS translational partition mean");
    Check(std::abs(second/samples-shape*(shape+1)/(total*(total+1)))<0.005,"Wrong partition second moment");
    Check(std::abs(meanRot1/samples-r/total)<0.005,"Wrong individual rotational partition");
}
void CheckRelaxation(double omega) {
    RotationalDOF=2; RotationalCollisionNumber=5;
    ViscosityIndex=omega; Omega=2*omega-1;
    TFree=1000; SigmaRef=1; CrRef=std::sqrt(TFree);
    Weight=1; Dt=0.0001;
    constexpr int count=600;
    int indices[count];
    double momentum[3]={0,0,0}, initial=0;
    for(int i=0;i<count;++i) {
        indices[i]=i;
        for (double &v : P[i].V)
            v=std::sqrt(-2*TFree*std::log(1-brng()))*std::cos(2*std::acos(-1)*brng());
        P[i].ERot=0;
        initial+=Energy(P[i]);
        for(int m=0;m<3;++m) momentum[m]+=P[i].V[m];
    }
    double bulk=0;
    for(double v:momentum) bulk+=0.5*MoleculeMass*v*v/count;
    const double expected=2*(initial-bulk)/(5*count*BOLTZMANN_CONSTANT);
    double tr=0, tt=0;
    for(int step=0;step<600;++step) {
        BinaryCollisionsInCell(1,count,indices);
        if(step>=300) {
            double rotational=0, kinetic=0;
            for(int i=0;i<count;++i) {rotational+=P[i].ERot; kinetic+=Energy(P[i])-P[i].ERot;}
            tr+=rotational/(count*BOLTZMANN_CONSTANT);
            tt+=2*(kinetic-bulk)/(3*count*BOLTZMANN_CONSTANT);
        }
    }
    Check(std::abs(tr/300/expected-1)<0.04,"Rotation did not equilibrate");
    Check(std::abs(tt/300/expected-1)<0.04,"Translation did not equilibrate");
    double final=0;
    for(int i=0;i<count;++i) final+=Energy(P[i]);
    Check(std::abs(final/initial-1)<1e-11,"Closed-gas total energy drift");
}
}
int main(int argc,char **argv) {
    MPI_Init(&argc,&argv);
    SetSeed(12345,67890);
    MoleculeMass=BOLTZMANN_CONSTANT;
    for(int dof:{2,3}) for(double omega:{0.5,0.81,1.0}) CheckPartition(dof,omega);
    for(double omega:{0.5,0.81,1.0}) CheckRelaxation(omega);

    // Disabled rotation reproduces elastic scattering, including the RNG stream.
    RotationalDOF=0;
    PCL a={{0,0},{2,3,4},7}, b={{0,0},{-1,2,0},8}, c=a,d=b;
    SetSeed(123,456); ElasticCollision(c.V,d.V,Speed(c,d)); double next=brng();
    SetSeed(123,456); LarsenBorgnakkeCollision(a,b,Speed(a,b));
    for(int m=0;m<3;++m) Check(a.V[m]==c.V[m] && b.V[m]==d.V[m],"Disabled LB changed velocities");
    Check(a.ERot==7 && b.ERot==8 && brng()==next,"Disabled LB changed energy/RNG");
    Check(SampleRotationalEnergy(300)==0,"Monatomic initialization must have zero rotation");
    RotationalDOF=2;
    for(double z:{0.0,-1.0,std::numeric_limits<double>::quiet_NaN()}) {
        RotationalCollisionNumber=z;
        bool rejected=false;
        try {ValidateRotationalParameters();} catch(const std::invalid_argument &) {rejected=true;}
        Check(rejected,"Invalid relaxation number accepted");
    }
    RotationalCollisionNumber=5; ViscosityIndex=0.81;
    ValidateRotationalParameters();
    for (int dof : {-1, 1, 4}) {
        RotationalDOF=dof;
        bool rejected=false;
        try {ValidateRotationalParameters();} catch(const std::invalid_argument &) {rejected=true;}
        Check(rejected,"Invalid rotational degrees of freedom accepted");
    }
    RotationalDOF=2;
    for (double alpha : {-0.1, 1.1, std::numeric_limits<double>::quiet_NaN()}) {
        RotationalWallAccommodation=alpha;
        bool rejected=false;
        try {ValidateRotationalParameters();} catch(const std::invalid_argument &) {rejected=true;}
        Check(rejected,"Invalid rotational wall accommodation accepted");
    }
    RotationalWallAccommodation=1;
    double mean=0,second=0;
    for(int i=0;i<50000;++i) {
        double e=SampleRotationalEnergy(300)/(300*BOLTZMANN_CONSTANT);
        mean+=e;second+=e*e;
    }
    Check(std::abs(mean/50000-1)<0.02 && std::abs(second/50000-2)<0.06,"Wrong thermal rotational distribution");
    a.ERot=7;
    RotationalWallAccommodation=1;
    RelaxRotationAtWall(a,300,true); Check(a.ERot==7,"Specular wall changed rotation");
    RotationalWallAccommodation=0;
    RelaxRotationAtWall(a,300,false); Check(a.ERot==7,"Nonaccommodating wall changed rotation");
    RotationalWallAccommodation=1;
    RelaxRotationAtWall(a,300,false); Check(a.ERot>=0 && a.ERot<1e-17,"Thermal wall did not reset rotation");

    PCL zero1{},zero2{};
    RotationalCollisionNumber=1;
    LarsenBorgnakkeCollision(zero1,zero2,0);
    Check(Energy(zero1)==0 && Energy(zero2)==0,"Zero-energy collision became nonfinite");
    RotationalCollisionNumber=5;
    Setup();
    Check(std::abs(UFree*UFree/(MaFree*MaFree*BOLTZMANN_CONSTANT*TFree/MoleculeMass)-1.4)<1e-12,
          "Molecular Mach conversion must use gamma=7/5");
    NP=0;Weight=1;
    GenerateNewParticles(10,10,11,11,300/DZ,0,0,TFree,0);
    Check(NP==300,"Unexpected test initialization count");
    for(int i=0;i<NP;++i) Check(P[i].ERot>0,"New molecule lacks rotational energy");
    RotationalDOF=0;NP=0;
    GenerateNewParticles(10,10,11,11,300/DZ,0,0,TFree,1);
    for(int i=0;i<NP;++i) Check(P[i].ERot==0,"Reused monatomic slot retained rotation");
    RotationalDOF=2;

    // Array extents and the new members must survive real MPI packing.
    CreateMPIParticleType(); CreateMPICellType();
    PCL sent[2]={a,b}, received[2]{};
    MPI_Sendrecv(sent,2,MPI_PCL,0,0,received,2,MPI_PCL,0,0,MPI_COMM_SELF,MPI_STATUS_IGNORE);
    for(int i=0;i<2;++i) {
        Check(received[i].ERot==sent[i].ERot,"MPI lost rotational energy");
        for(int m=0;m<3;++m) Check(received[i].V[m]==sent[i].V[m],"MPI particle extent incorrect");
    }
    CELL cells[2]{}, receivedCells[2]{};
    cells[0].CountERot=12;cells[1].CountERot=24;cells[1].CountNC=5;
    MPI_Sendrecv(cells,2,MPI_CELL,0,1,receivedCells,2,MPI_CELL,0,1,MPI_COMM_SELF,MPI_STATUS_IGNORE);
    Check(receivedCells[0].CountERot==12 && receivedCells[1].CountERot==24
          && receivedCells[1].CountNC==5,"MPI lost rotational cell moments");
    NP=1;LocalNX=LocalNY=1;NPC[0][0]=1;IPC[0][0][0]=0;C[0][0]={};
    P[0].ERot=2e-21;Sampling();
    Check(C[0][0].CountERot==P[0].ERot,"Sampling lost rotational energy");
    MPI_Type_free(&MPI_PCL);MPI_Type_free(&MPI_CELL);MPI_Finalize();
    std::cout << "LB conservation, partition, equilibration, initialization, walls, sampling and MPI passed.\n";
}
