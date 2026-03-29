//  Revised and used by Zhaoyang Zhang in 2/25/2020
//  Created by Julian Landaw on 12/25/16.
//  Copyright 2016 Julian Landaw. All rights reserved.

//  Original LR1 + I_to (LRd_94)
//  tau_D, tau_F, tau_X
//  I_to in LRd_94
//  LR1CellIto.cu

//  Implementation of the LR1 Model, with LRd94 Ito
//  New Adding I_to in LRd94 model
//

#include <iostream>
#include <iomanip>
#include <math.h>
#include <cmath>
#include <fstream>
#include <stdlib.h>
#include <stdio.h>
#include "LR1CellIto.cuh"

#ifndef LR1CellIto_cu
#define LR1CellIto_cu

#ifndef dshift 
#define dshift 		0.0
#endif

#ifndef m_shift 
#define m_shift 	0.0
#endif

#ifndef h_shift 
#define h_shift 	0.0
#endif

#define nai 		18.0
#define nao 		140.0
#define ki 			145.0
#define ko 			5.4
#define cao 		1.8

// Paras for Control
#define gna 		23.0		//G_Na
#define ibarca 		0.09		//G_si
#define gkr 		0.282		//G_K
#define prnak 		0.01833
#define gk1 		0.6047		//G_K1
#define gpk 		0.0183		//G_Kp
#define ibbar 		0.03921		//G_b
#define gitodv 		0.5			//G_to
#define fshift 		0.0

#define R 			8314.0
#define frdy 		96485.0
#define temp 		310.0
#define zna 		1.0
#define zk 			1.0
#define zca 		2.0
#define frt 		0.037435883507803
#define rtf 		26.712338705498265

#ifndef DV_MAX
#define DV_MAX 		0.1
#endif

#ifndef ADAPTIVE
#define ADAPTIVE 	10
#endif

#ifndef stimulus
#define stimulus 	-80.0
#endif

#ifndef stimduration
#define stimduration 0.5
#endif

// Initial Conditions
template <int ncellsX, int ncellsY>
__host__ LR1CellIto<ncellsX, ncellsY>::LR1CellIto()
{
    for (int i = 0; i < ncellsX; i++) {
        for (int k = 0; k < ncellsY; k++) {
            v[i][k] 	= -78.90;
            m[i][k] 	= 0.005;
            h[i][k] 	= 0.95;
            j[i][k] 	= 0.95;
            d[i][k] 	= 0.0050;
            f[i][k] 	= 0.99995;
            xr[i][k] 	= 0.090;
            cai[i][k] 	= 0.0002;
            zdv[i][k] 	= 0.0120892;
            ydv[i][k] 	= 0.999978;
            diffcurrent[i][k] = 0.0;
            //itofac[i][k]  = 1.0;
            //tauXfac[i][k] = 1.0;
        }
    }
}

template <int ncellsX, int ncellsY>
__host__ __device__ bool LR1CellIto<ncellsX, ncellsY>::iterate(const int idx, const int idy, double dt, double st, double dv_max) {
    double dm, dh, dj, dd, df, dzdv, dydv, dxr, dcai;
    double ina, ical, ito, ikr, ik1, ipk, ib, dv;
    
    ina 	= comp_ina(idx, idy, dt, dm, dh, dj);
    ical 	= comp_ical(idx, idy, dt, dd, df);
    ito 	= comp_ito(idx, idy, dt, dzdv, dydv);
    ikr 	= comp_ikr(idx, idy, dt, dxr);
    ik1 	= comp_ik1(idx, idy);
    ipk 	= comp_ipk(idx, idy);
    ib 		= comp_ib(idx, idy);
    dv 		= (diffcurrent[idx][idy] - (ikr + ik1 + ito + ina + ical + ib + ipk + st))*dt;
    
    //Comment this out to remove adaptive time-stepping
    //if (dv_max > 0 && dv > dv_max) {return false;}
    //!
	//Adaptive
	
    comp_calcdyn(idx, idy, ical, dcai);
    
    v[idx][idy] += dv;
    m[idx][idy] += dm*dt;
    h[idx][idy] += dh*dt;
    j[idx][idy] += dj*dt;
    d[idx][idy] += dd*dt;
    f[idx][idy] += df*dt;
    zdv[idx][idy] += dzdv*dt;
    ydv[idx][idy] += dydv*dt;
    xr[idx][idy] += dxr*dt;
    cai[idx][idy] += dcai*dt;
    
    return true;
}

//Adaptive Step
template <int ncellsX, int ncellsY>
__host__ __device__ void LR1CellIto<ncellsX, ncellsY>::stepdt (const int idx, const int idy, double dt, double st) {
    if (idx > -1 && idy > -1 && idx < ncellsX && idy < ncellsY) {
        bool success = iterate(idx, idy, dt, st, DV_MAX);
        if (!success) {
            for (int i = 0; i < ADAPTIVE; i++) {
                iterate(idx, idy, dt/ADAPTIVE, st, -1);
            }
        }
    }
}

//  Fast sodium current (I_Na)
// m_shift, h_shift, tau_H
//!----------------------------------------------------------------------------------------------------------------------------------
template <int ncellsX, int ncellsY>
__host__ __device__ double LR1CellIto<ncellsX, ncellsY>::comp_ina (int idx, int idy, double dt, double& dm, double& dh, double& dj) //Fast Sodium Current
{
    double ena, mtau, htau, jtau, mss, hss, jss, ina;
    double am, bm, ah, bh, aj, bj;
    
    ena = (rtf/zna)*log(nao/nai);
    
    if (((v[idx][idy]+m_shift) - 47.13)*((v[idx][idy]+m_shift) - 47.13) < 1e-4) {
        am = 0.32/1.1;
    }
    else {
        am = 0.32*((v[idx][idy]+m_shift)+47.13)/(1.0-exp(-0.1*((v[idx][idy]+m_shift)+47.13)));
    }
    bm = 0.08*exp(-(v[idx][idy]+m_shift)/11.0);
	//m
    
    if ((v[idx][idy]+h_shift) < -40.0) {
        ah = 0.135*exp((80+(v[idx][idy]+h_shift))/-6.8);
        bh = 3.56*exp(0.079*(v[idx][idy]+h_shift))+310000*exp(0.35*(v[idx][idy]+h_shift));
    }
    else {
        ah = 0.0;
        bh = 1.0/(0.13*(1.0+exp(((v[idx][idy]+h_shift)+10.66)/-11.1)));
    }
	//h
	
    if (v[idx][idy] < -40.0) {
        aj = (-127140*exp(0.2444*v[idx][idy])-0.00003474*exp(-0.04391*v[idx][idy]))*((v[idx][idy]+37.78)/(1.0+exp(0.311*(v[idx][idy]+79.23))));
        bj = (0.1212*exp(-0.01052*v[idx][idy]))/(1.0+exp(-0.1378*(v[idx][idy]+40.14)));
    }
    else {
        aj = 0.0;
        bj = (0.3*exp(-0.0000002535*v[idx][idy]))/(1.0+exp(-0.1*(v[idx][idy]+32.0)));
    }
	//j
    
    mtau = 1.0/(am+bm);
    htau = 1.0/(ah+bh);
    jtau = 1.0/(aj+bj);
    
    mss = am*mtau;
    hss = ah*htau;
    jss = aj*jtau;

    htau = tauHfac[idx][idy]*htau;
	//!---------------------------------------------------------------------------------------------------------------------------------------------------------------
	
    ina = gna*m[idx][idy]*m[idx][idy]*m[idx][idy]*h[idx][idy]*j[idx][idy]*(v[idx][idy]-ena);
    
    dm = (mss-(mss-m[idx][idy])*exp(-dt/mtau) - m[idx][idy])/dt;
    dh = (hss-(hss-h[idx][idy])*exp(-dt/htau) - h[idx][idy])/dt;
    dj = (jss-(jss-j[idx][idy])*exp(-dt/jtau) - j[idx][idy])/dt;
    
    return inafac[idx][idy]*ina;
}

// Slow inward Calcium current (I_si)
// dshift, fshift, tau_D, tau_F
//-----------------------------------------------------------------------------
template <int ncellsX, int ncellsY>
__host__ __device__ double LR1CellIto<ncellsX, ncellsY>::comp_ical (int idx, int idy, double dt, double& dd, double& df) // L-type Calcium Current
{
    double ad, bd, af, bf, taud, tauf, dss, fss, ical;
    
    ad = 0.095*exp(-0.01*(v[idx][idy] + dshift-5.0))/(1.0+exp(-0.072*(v[idx][idy] + dshift-5.0)));
    bd = 0.07*exp(-0.017*(v[idx][idy] + dshift+44.0))/(1.0+exp(0.05*(v[idx][idy] + dshift+44.0)));
    af = 0.012*exp(-0.008*(v[idx][idy]-fshift+28.0))/(1.0+exp(0.15*(v[idx][idy]-fshift+28.0)));
    bf = 0.0065*exp(-0.02*(v[idx][idy]-fshift+30.0))/(1.0+exp(-0.2*(v[idx][idy]-fshift+30.0)));
	
    taud = 1.0/(ad+bd);
    tauf = 1.0/(af+bf);
    dss = ad/(ad+bd);
    fss = af/(af+bf);
	
    taud = tauDfac[idx][idy]*taud;
    tauf = tauFfac[idx][idy]*tauf;
	//!---------------------------------------------------------------------------------------------------------------------------------------------------------------
   
    //ical = ibarca*d[idx][idy]*f[idx][idy]*(v[idx][idy] - (7.7 - 13.0287*log(cai[idx][idy])));
	ical = ibarca*d[idx][idy]*f[idx][idy]*(v[idx][idy] - 80.0);
    
    dd = (dss - (dss - d[idx][idy])*exp(-dt/taud) - d[idx][idy])/dt;
    df = (fss - (fss - f[idx][idy])*exp(-dt/tauf) - f[idx][idy])/dt;
    
    return icalfac[idx][idy]*ical;
}

#ifndef zshift
#define zshift 0.0
#endif

#ifndef yshift
#define yshift 0.0
#endif

//  I_to in LRd_94 model (I_to)
//!----------------------------------------------------------------------------------------------------------------------------------
template <int ncellsX, int ncellsY>
__host__ __device__ double LR1CellIto<ncellsX, ncellsY>::comp_ito (int idx, int idy, double dt, double& dzdv, double& dydv)
{
    double ekr, ito;
    
    ekr = -77.0;
	
	//I_to fast
	//double gitodv = 0.5;
	double rvdv = exp(v[idx][idy]/100.0);
	double azdv = (10.0*exp((v[idx][idy]-40.0)/25.0))/(1+exp((v[idx][idy]-40.0)/25.0));
	double bzdv = (10.0*exp(-(v[idx][idy]+90.0)/25.0))/(1+exp(-(v[idx][idy]+90.0)/25.0));
	double tauzdv = 1.0/(azdv+bzdv);
	double zssdv = azdv/(azdv+bzdv);
	double aydv = 0.015/(1+exp((v[idx][idy]+60.0)/5.0));
	double bydv = (0.1*exp((v[idx][idy]+25)/5.0))/(1+exp((v[idx][idy]+25.0)/5.0));
	double tauydv = 1.0/(aydv+bydv);
	double yssdv = aydv/(aydv+bydv);
	
	ito = gitodv*zdv[idx][idy]*zdv[idx][idy]*zdv[idx][idy]*ydv[idx][idy]*rvdv*(v[idx][idy]-ekr);
	//I_to

    dzdv = (zssdv-(zssdv-zdv[idx][idy])*exp(-dt/tauzdv) - zdv[idx][idy])/dt; // Really this is Xto,f
    dydv = (yssdv-(yssdv-ydv[idx][idy])*exp(-dt/tauydv) - ydv[idx][idy])/dt;
	
    return itofac[idx][idy]*ito;
}

// Time-dependent potassium current (I_K)
// tau_X
template <int ncellsX, int ncellsY>
__host__ __device__ double LR1CellIto<ncellsX, ncellsY>::comp_ikr (int idx, int idy, double dt, double& dxr)
{
    double ekr, r, ax, bx, tauxr, xrss,  ikr;
    
    ekr = (rtf/zk)*log((ko + prnak*nao)/(ki + prnak*nai));
    
    r = (v[idx][idy] > -100.0) ? 2.837*(exp(0.04*(v[idx][idy] + 77)) - 1.0)/((v[idx][idy] + 77.0)*exp(0.04*(v[idx][idy] + 35.0))) : 1.0;
    
    if(fabs(v[idx][idy]+77.0)<1e-4) r=0.60880;
	
	ax = 0.0005*exp(0.083*(v[idx][idy] + 50))/(1.0 + exp(0.057*(v[idx][idy] + 50)));
    bx = 0.0013*exp(-0.06*(v[idx][idy]+20))/(1.0+exp(-0.04*(v[idx][idy]+20)));
    tauxr = 1.0/(ax+bx);
    xrss = ax*tauxr;
	
    tauxr = tauXfac[idx][idy]*tauxr;
	//!----------------------------------------------------------------------------------------------------------------------------------
    
    ikr = gkr*sqrt(ko/5.4)*xr[idx][idy]*r*(v[idx][idy] - ekr);
    
    dxr = (xrss - (xrss - xr[idx][idy])*exp(-dt/tauxr) - xr[idx][idy])/dt;
    
    return ikfac[idx][idy]*ikr;
}

// Time-independent potassium current (I_K1)
template <int ncellsX, int ncellsY>
__host__ __device__ double LR1CellIto<ncellsX, ncellsY>::comp_ik1 (int idx, int idy)
{
    double ek, ak1, bk1, xk1ss, ik1;
    
    ek = (rtf/zk)*log(ko/ki);
    
    ak1 = 1.02/(1+exp(0.2385*(v[idx][idy]-ek-59.215)));
    bk1 = (0.49124*exp(0.08032*(v[idx][idy]-ek+5.476))+exp(0.06175*(v[idx][idy]-ek-594.31)))/(1.0+exp(-0.5143*(v[idx][idy]-ek+4.753)));
    xk1ss = ak1/(ak1 + bk1);
    ik1 = gk1*sqrt(ko/5.4)*xk1ss*(v[idx][idy] - ek);
    
    return ikifac[idx][idy]*ik1;
}

// Plateau potassium current (I_Kp)
template <int ncellsX, int ncellsY>
__host__ __device__ double LR1CellIto<ncellsX, ncellsY>::comp_ipk (int idx, int idy)
{
    double ek, ipk, kp;
    
    ek = (rtf/zk)*log(ko/ki);
    kp = 1.0/(1.0+exp((7.488-v[idx][idy])/5.98));
    ipk = gpk*kp*(v[idx][idy]-ek);
    return ipk;
}

//Background current (I_b)
template <int ncellsX, int ncellsY>
__host__ __device__ double LR1CellIto<ncellsX, ncellsY>::comp_ib (int idx, int idy)
{
    return ibbar*(v[idx][idy] + 59.87);
}

// Ca Dynamics
template <int ncellsX, int ncellsY>
__host__ __device__ void LR1CellIto<ncellsX, ncellsY>::comp_calcdyn (int idx, int idy, double ical, double& dcai) // MAKE SURE THIS IS COMPUTED AFTER ALL OTHER CURRENTS
{
    dcai = -0.0001*ical + 0.07*(0.0001 - cai[idx][idy]);
}

// Set cell
template <int ncellsX, int ncellsY>
__host__ __device__ void LR1CellIto<ncellsX, ncellsY>::setcell (int idx, int idy, LR1CellIto<1,1>* newcell)
{
    v[idx][idy] 			= newcell->v[0][0];
    cai[idx][idy] 			= newcell->cai[0][0];
    m[idx][idy] 			= newcell->m[0][0];
    h[idx][idy] 			= newcell->h[0][0];
    j[idx][idy] 			= newcell->j[0][0];
    xr[idx][idy] 			= newcell->xr[0][0];
    d[idx][idy] 			= newcell->d[0][0];
    f[idx][idy] 			= newcell->f[0][0];
    zdv[idx][idy] 			= newcell->zdv[0][0];
    ydv[idx][idy] 			= newcell->ydv[0][0];
    diffcurrent[idx][idy] = newcell->diffcurrent[0][0];
    itofac[idx][idy] 		= newcell->itofac[0][0];
    inafac[idx][idy] 		= newcell->inafac[0][0];
    icalfac[idx][idy] 		= newcell->icalfac[0][0];
    ikfac[idx][idy] 		= newcell->ikfac[0][0];
    ikifac[idx][idy] 		= newcell->ikifac[0][0];
    //tauXfac[idx][idy] 		= newcell->tauXfac[0][0];
}

// Get Cell
template <int ncellsX, int ncellsY>
__host__ __device__ void LR1CellIto<ncellsX, ncellsY>::getcell (int idx, int idy, LR1CellIto<1,1>* newcell)
{
    newcell->v[0][0] 		= v[idx][idy];
    newcell->cai[0][0] 		= cai[idx][idy];
    newcell->m[0][0] 		= m[idx][idy];
    newcell->h[0][0] 		= h[idx][idy];
    newcell->j[0][0] 		= j[idx][idy];
    newcell->xr[0][0] 		= xr[idx][idy];
    newcell->d[0][0] 		= d[idx][idy];
    newcell->f[0][0] 		= f[idx][idy];
    newcell->zdv[0][0] 		= zdv[idx][idy];
    newcell->ydv[0][0] 		= ydv[idx][idy];
    newcell->diffcurrent[0][0] = diffcurrent[idx][idy];
    newcell->itofac[0][0] 	= itofac[idx][idy];
    newcell->inafac[0][0] 	= inafac[idx][idy];
    newcell->icalfac[0][0] 	= icalfac[idx][idy];
    newcell->ikfac[0][0] 	= ikfac[idx][idy];
    newcell->ikifac[0][0] 	= ikifac[idx][idy];
    //newcell->tauXfac[0][0] 	= tauXfac[idx][idy];
}
#endif 
// LR1CellIto_cu