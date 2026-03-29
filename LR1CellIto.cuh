//
//  LR1CellIto.cuh
//
//  Implementation of the LR1 Model, with UCLA Ito
//  Created by Julian Landaw on 12/25/16.
//  Copyright 2016 Julian Landaw. All rights reserved.
//

#ifndef LR1CellIto_cuh
#define LR1CellIto_cuh

template <int ncellsX, int ncellsY>
class LR1CellIto
{
public:
    double v[ncellsX][ncellsY]; 				//Membrane voltage
    double diffcurrent[ncellsX][ncellsY];
    double cai[ncellsX][ncellsY];
    
    /* Fast Sodium Current (time dependant) */
    double m[ncellsX][ncellsY]; 				// Na activation
    double h[ncellsX][ncellsY]; 				// Na inactivation
    double j[ncellsX][ncellsY]; 				// Na inactivation
    
    /* L-type Calcium Window Current ([Ca] dependent) */
    double d[ncellsX][ncellsY];
    double f[ncellsX][ncellsY];
    
    double xr[ncellsX][ncellsY];
    
    /* Ito Transient Outward Current (Dumaine et al. Circ Res 1999;85:803-809) */
    double zdv[ncellsX][ncellsY]; 				// Ito activation
    double ydv[ncellsX][ncellsY]; 				// Ito inactivation

    double itofac[ncellsX][ncellsY];
    double inafac[ncellsX][ncellsY];
    double icalfac[ncellsX][ncellsY];
    double ikfac[ncellsX][ncellsY];
    double ikifac[ncellsX][ncellsY];
	
    double tauHfac[ncellsX][ncellsY];
    double tauDfac[ncellsX][ncellsY];
    double tauFfac[ncellsX][ncellsY];
    double tauXfac[ncellsX][ncellsY];
    
    __host__ LR1CellIto();
    
    __host__ __device__ bool 	iterate(const int idx, const int idy, double dt, double st, double dv_max);
    
    __host__ __device__ void 	stepdt(const int idx, const int idy, double dt, double st);
    
    __host__ __device__ double 	comp_ina (int idx, int idy, double dt, double& dm, double& dh, double& dj); //Fast Sodium Current
    
    __host__ __device__ double 	comp_ical (int idx, int idy, double dt, double& dd, double& df); // L-type Calcium Current
    
    __host__ __device__ double 	comp_ito (int idx, int idy, double dt, double& dzdv, double& dydv);
    
    __host__ __device__ double 	comp_ikr (int idx, int idy, double dt, double& dxr);
    
    __host__ __device__ double 	comp_ik1 (int idx, int idy);
    
    __host__ __device__ double 	comp_ipk (int idx, int idy);
    
    __host__ __device__ double 	comp_ib (int idx, int idy);
    
    __host__ __device__ void 	comp_calcdyn (int idx, int idy, double ical, double& dcai); // MAKE SURE THIS IS COMPUTED AFTER ALL OTHER CURRENTS
    
    __host__ __device__ void 	setcell (int idx, int idy, LR1CellIto<1,1>* newcell);
    
    __host__ __device__ void 	getcell (int idx, int idy, LR1CellIto<1,1>* newcell);
};

#endif // LR1CellIto_cuh

