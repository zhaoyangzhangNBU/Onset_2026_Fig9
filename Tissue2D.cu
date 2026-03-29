//  Tissue2D.cu

// DX=DY=0.015
// Set up the APs by Voltage Clamping (Fast or Slow form)

//  Structure for analyzing the dynamics of variables (e.g. nai, ki)
//  as a function of PCL and APD. This structure allows the user to give
//  two APDs, one APD for set number of beats (BEATS1) and the other APD
//  for another set number of beats (BEATS2)
//
//  Created by Julian Landaw on 1/7/17.
//  Revised and used by Zhaoyang Zhang 2/25/2020
//  Copyright 2016 Julian Landaw. All rights reserved.
//

#include "Tissue2D.cuh"

#ifndef Tissue2D_cu
#define Tissue2D_cu

#ifndef threshold
#define threshold 	-75.0
#endif

#ifndef stimulus
#define stimulus 	-80.0
#endif

#ifndef stimduration
#define stimduration 0.5
#endif

#ifndef DV_MAX
#define DV_MAX 		0.1
#endif

#ifndef ADAPTIVE
#define ADAPTIVE 	10
#endif

#ifndef stimt
#define stimt 		100.0
#endif

#ifndef Voltage_C
#define Voltage_C 	-10.0
#endif

#ifndef Voltage_off
#define Voltage_off -55.0
#endif

#ifndef T_clamp
#define T_clamp 	300.0
#endif

#define t_Para 			1900.0
#define t_Para2 		9500.0

// dx=dy=0.015
template <template<int,int> class typecell, int ncellsX, int ncellsY>
__host__ Tissue2D<typecell, ncellsX, ncellsY>::Tissue2D() {
    pcl = 1000;
    numstimulusX = 10;
    numstimulusY = 10;
    for (int i = 0; i < ncellsX; i++) {
        for (int jj = 0; jj < ncellsY; jj++) {
            Dx[i][jj] = 0;
            Dy[i][jj] = 0;
        }
    }
    for (int i = 0; i < COMPRESSSIZEX; i++) {
        for (int jj = 0; jj < COMPRESSSIZEY; jj++) {
            compress_v[i][jj] = 0.0;
        }
    }
    dx = 0.015;  		//1.0/80.0;
    dy = 0.015;  		//1.0/80.0;
    stimtime = 0;
    t_spiralwave = -1;
    centerdepolarized = false;
    compress_x = (ncellsX + COMPRESSSIZEX - 1)/COMPRESSSIZEX;
    compress_y = (ncellsY + COMPRESSSIZEY - 1)/COMPRESSSIZEY;
}

template <template<int,int> class typecell, int ncellsX, int ncellsY>
__host__ Tissue2D<typecell, ncellsX, ncellsY>::Tissue2D(double _pcl, int _numstimulusX, int _numstimulusY) {
    pcl = _pcl;
    numstimulusX = _numstimulusX;
    numstimulusY = _numstimulusY;
    for (int i = 0; i < ncellsX; i++) {
        for (int jj = 0; jj < ncellsY; jj++) {
            Dx[i][jj] = 0;
            Dy[i][jj] = 0;
        }
    }
    for (int i = 0; i < COMPRESSSIZEX; i++) {
        for (int jj = 0; jj < COMPRESSSIZEY; jj++) {
            compress_v[i][jj] = 0.0;
        }
    }
    dx = 0.015;  		//1.0/80.0;
    dy = 0.015;  		//1.0/80.0;
    stimtime = 0;
    t_spiralwave = -1;
    centerdepolarized = false;
    compress_x = (ncellsX + COMPRESSSIZEX - 1)/COMPRESSSIZEX;
    compress_y = (ncellsY + COMPRESSSIZEY - 1)/COMPRESSSIZEY;
}

//*********************************   stimulus  ************************************************
template <template<int,int> class typecell, int ncellsX, int ncellsY>
__host__ __device__ void Tissue2D<typecell, ncellsX, ncellsY>::iterate(const int idx, const int idy, double commondt, double t) {
 if (idx < ncellsX && idy < ncellsY) {     
	 
		
		if(t<t_Para)
		{	
				Cells.icalfac[idx][idy] = 1.0/0.09*(0.170);
		}
		else
		{
				Cells.icalfac[idx][idy] = 1.0/0.09*(0.170-0.050*(t-t_Para)/(200.0*1.0));
				if(Cells.icalfac[idx][idy]<0.120/0.09) Cells.icalfac[idx][idy]=0.120/0.09;
		}
		//LCC
		
		if(t>t_Para2&&t<11000.0)
		{
				if(idy<ncellsY*5/8)
				{				
						Cells.ikfac[idx][idy]  = 1.0/0.282*(0.350+0.20*fabs(idx-NCELLSX/2.0)/(NCELLSX/2.0))*(1.0-0.050*(t-t_Para2)/(700.0*3.0));		//Down	
						if(idy<ncellsY*2/8)
						{				
								Cells.ikfac[idx][idy]  = 1.0/0.282*(0.60)*(1.0-0.050*(t-t_Para2)/(700.0*3.0));		//Down	

						}
				}
				else
				{
						Cells.ikfac[idx][idy]= 1.0e0/0.282*(0.50)*(1.0-0.050*(t-t_Para2)/(700.0*3.0));													//UP
				}
		}



		if (((idx > (1*ncellsX/4-5+ncellsX/16) && idx < (1*ncellsX/4+5+ncellsX/16))
		   ||(idx > (3*ncellsX/4-5-ncellsX/16) && idx < (3*ncellsX/4+5-ncellsX/16))) 
		&& idy >= (ncellsY-6) && t > stimtime - commondt/4.0 && t < stimtime + stimduration - commondt/4.0) {
            Cells.stepdt(idx, idy, commondt, stimulus);
        }      
        else {
            Cells.stepdt(idx, idy, commondt, 0);
        }
    }
}

template <template<int,int> class typecell, int ncellsX, int ncellsY>
__host__ __device__ void Tissue2D<typecell, ncellsX, ncellsY>::diffuse(const int idx, const int idy) {
    //int index = ncellsX*idy + idx;
    //int indexUP = ncellsX*(idy + 1) + idx;
    //int indexDOWN = ncellsX*(idy - 1) + idx;
    //int indexRIGHT = ncellsX*idy + idx + 1;
    //int indexLEFT = ncellsX*idy + idx - 1;

    double diffcurrentX = 0;
    double diffcurrentY = 0;

    if (ncellsX > 1) {
        if (idx == 0) {
            diffcurrentX = Dx[idx][idy]*(Cells.v[idx+1][idy] - Cells.v[idx][idy]);
        }
        else if (idx < ncellsX - 1) {
            diffcurrentX = Dx[idx][idy]*(Cells.v[idx+1][idy] - Cells.v[idx][idy]) + Dx[idx-1][idy]*(Cells.v[idx-1][idy] - Cells.v[idx][idy]);
        }
        else if (idx == ncellsX - 1) {
            diffcurrentX = Dx[idx-1][idy]*(Cells.v[idx-1][idy] - Cells.v[idx][idy]);
        }
    }

    if (ncellsY > 1) {
        if (idy == 0) {
            diffcurrentY = Dy[idx][idy]*(Cells.v[idx][idy+1] - Cells.v[idx][idy]);
        }
        else if (idy < ncellsY - 1) {
            diffcurrentY = Dy[idx][idy]*(Cells.v[idx][idy+1] - Cells.v[idx][idy]) + Dy[idx][idy-1]*(Cells.v[idx][idy-1] - Cells.v[idx][idy]);
        }
        else if (idy == ncellsY - 1) {
            diffcurrentY = Dy[idx][idy-1]*(Cells.v[idx][idy-1] - Cells.v[idx][idy]);
        }
    }

    Cells.diffcurrent[idx][idy] = diffcurrentX/(dx*dx) + diffcurrentY/(dy*dy);
}

template <template<int,int> class typecell, int ncellsX, int ncellsY>
__host__ __device__ void Tissue2D<typecell, ncellsX, ncellsY>::compressvoltage(const int idx, const int idy) {
    double output_v = 0.0;
    int compresscounter = 0;
    int idxnew = compress_x*idx;
    int idynew = compress_y*idy;
    for (int k = 0; k <= compress_x; k++) {
        for (int ll = 0; ll <= compress_y; ll++) {
            if (idxnew + k < ncellsX && idynew + ll < ncellsY) {
                output_v += Cells.v[idxnew + k][idynew + ll];
                compresscounter += 1;
            }
        }
    }
    //compress_v[idx][idy] = output_v/compresscounter;
	compress_v[idx][idy] = Cells.v[idxnew][idynew];
}

template <template<int,int> class typecell, int ncellsX, int ncellsY>
__host__ ECGProbe<typecell, ncellsX, ncellsY>::ECGProbe(double _posx, double _posy, double _posz) 
{
    posx = _posx;
    posy = _posy;
    posz = _posz;
    for (int i = 0; i < ncellsX; i++) {
        for (int jj = 0; jj < ncellsY; jj++) {
            vecsum[i][jj] = 0.0;
        }
    }
    for (int i = 0; i < BLOCKSX; i++) {
        for (int jj = 0; jj < BLOCKSY; jj++) {
            ecgvals[i][jj] = 0.0;
        }
    }
}
//--------------------------------------------------------------------------- Debug ecgvals -----------------------------------------------------------------------------------------------------


template <template<int,int> class typecell, int ncellsX, int ncellsY>
__host__ __device__ void ECGProbe<typecell, ncellsX, ncellsY>::ECGcalc(const int idx, const int idy, Tissue2D<typecell, ncellsX, ncellsY>* h_cells) 
{
    double xcoord, ycoord, zcoord, rsquare; // Position variables
    double dvdx = 0.0; 
    double dvdy = 0.0; // grad V variables
    //int index = ncellsX*idy + idx;
    //int indexUP = ncellsX*(idy + 1) + idx;
    //int indexDOWN = ncellsX*(idy - 1) + idx;
    //int indexRIGHT = ncellsX*idy + idx + 1;
    //int indexLEFT = ncellsX*idy + idx - 1;
    double dx = h_cells->dx; double dy = h_cells->dy;
    
    xcoord = idx*(dx) - posx;
    ycoord = idy*(dy) - posy;
    zcoord = posz; // Since a 2D grid has no z-component
    rsquare = (xcoord*xcoord) + (ycoord*ycoord) + (zcoord*zcoord); 
    
    if (ncellsX > 1) {
        if (idx < ncellsX - 1) {
            dvdx = dvdx + (h_cells->Dx[idx][idy]/(dx*dx))*(h_cells->Cells.v[idx+1][idy] - h_cells->Cells.v[idx][idy])*dy/2.0; 
			// Right-component of D*grad(V), multiplied by dxdy/2, divided by 2 because the other component will be taken care of in the next if statement
        }
        
        if (idx > 0) {
            dvdx = dvdx + (h_cells->Dx[idx-1][idy]/(dx*dx))*(h_cells->Cells.v[idx][idy] - h_cells->Cells.v[idx-1][idy])*dy/2.0;
        }        
    }

    if (ncellsY > 1) {
        if (idy < ncellsY - 1) {
            dvdy = dvdy + (h_cells->Dy[idx][idy]/(dy*dy))*(h_cells->Cells.v[idx][idy+1] - h_cells->Cells.v[idx][idy])*dx/2.0;
        }
        
        if (idy > 0) {
            dvdy = dvdy + (h_cells->Dy[idx][idy-1]/(dy*dy))*(h_cells->Cells.v[idx][idy] - h_cells->Cells.v[idx][idy-1])*dx/2.0;
        }
    }
    
    vecsum[idx][idy] = 1.0*(dvdx*xcoord + dvdy*ycoord)/(pow(rsquare,1.5));
}

template <template<int,int> class typecell, int ncellsX, int ncellsY>
__global__ void iterateall(Tissue2D<typecell, ncellsX, ncellsY>* d_cells, double commondt, double t) {
    int idx = threadIdx.x + blockIdx.x*blockDim.x;
    int idy = threadIdx.y + blockIdx.y*blockDim.y;
    if (idx < ncellsX && idy < ncellsY) {
        d_cells->iterate(idx, idy, commondt, t);
    }
}

template <template<int,int> class typecell, int ncellsX, int ncellsY>
__global__ void diffuseall(Tissue2D<typecell, ncellsX, ncellsY>* d_cells) {
    int idx = threadIdx.x + blockIdx.x*blockDim.x;
    int idy = threadIdx.y + blockIdx.y*blockDim.y;
    if (idx < ncellsX && idy < ncellsY) {
        d_cells->diffuse(idx,idy);
    }
}

template <template<int,int> class typecell, int ncellsX, int ncellsY>
__global__ void ECGall(ECGProbe<typecell, ncellsX, ncellsY>* ECGp, Tissue2D<typecell, ncellsX, ncellsY>* d_cells) {
    int idx = threadIdx.x + blockIdx.x*blockDim.x;
    int idy = threadIdx.y + blockIdx.y*blockDim.y;
    if (idx < ncellsX && idy < ncellsY) {
        ECGp->ECGcalc(idx,idy,d_cells);
    }
}



template <template<int,int> class typecell, int ncellsX, int ncellsY>
__global__ void ECGsum(ECGProbe<typecell, ncellsX, ncellsY>* ECGp) {
   __shared__ double cache[THREADSPERBLOCKX][THREADSPERBLOCKY];
   int idx = threadIdx.x + blockIdx.x*blockDim.x;
   //int idy = threadIdx.y + blockIdx.y*blockDim.y;
   int idy;
   int cacheIndex_x = threadIdx.x;
   int cacheIndex_y = threadIdx.y;
   
   double newtemp = 0.0;
   
   while (idx < ncellsX) {
       idy = threadIdx.y + blockIdx.y*blockDim.y;
       while (idy < ncellsY) {
           newtemp += ECGp->vecsum[idx][idy];
           idy += blockDim.y*gridDim.y;
       }
       idx += blockDim.x*gridDim.x;
   }
   cache[cacheIndex_x][cacheIndex_y] = newtemp;
   __syncthreads();
   
   int i = blockDim.x/2;
   int jj;
   while (i != 0) {
      jj = blockDim.y/2;
      while (jj != 0) {
          if (cacheIndex_x < i && cacheIndex_y < jj) {
              cache[cacheIndex_x][cacheIndex_y] += cache[cacheIndex_x + i][cacheIndex_y + jj];
          }
          __syncthreads();
          jj /= 2;
      }
      i /= 2;
   }
   if (cacheIndex_x == 0 && cacheIndex_y == 0) {
      ECGp->ecgvals[blockIdx.x][blockIdx.y] = cache[0][0];
   }
}



template <template<int,int> class typecell, int ncellsX, int ncellsY>
__global__ void updatestim(Tissue2D<typecell, ncellsX, ncellsY>* d_cells, double t) {
    d_cells->stimtime = t;
}

template <template<int,int> class typecell, int ncellsX, int ncellsY>
__global__ void updatestimpcl(Tissue2D<typecell, ncellsX, ncellsY>* d_cells, double t) {
    if (t > d_cells->stimtime + d_cells->pcl/2.0) {
       d_cells->stimtime = d_cells->stimtime + d_cells->pcl;
    }
}

template <template<int,int> class typecell, int ncellsX, int ncellsY>
__global__ void checkforspiral(Tissue2D<typecell, ncellsX, ncellsY>* d_cells, double t) {
    if (d_cells->centerdepolarized == false && d_cells->Cells.v[ncellsX/2][ncellsY/2] > -55) {
        d_cells->centerdepolarized = true;
    }
    else if (d_cells->centerdepolarized && d_cells->t_spiralwave < 0 && d_cells->Cells.v[3*ncellsX/8][ncellsY/2] < Voltage_off) {
        d_cells->t_spiralwave = t + 0.1;   
    }
}

template <template<int,int> class typecell, int ncellsX, int ncellsY>
__global__ void compressvall(Tissue2D<typecell, ncellsX, ncellsY>* d_cells) {
   int idx = threadIdx.x + blockIdx.x*blockDim.x;
   int idy = threadIdx.y + blockIdx.y*blockDim.y;
   if (idx < COMPRESSSIZEX && idy < COMPRESSSIZEY) {
       d_cells->compressvoltage(idx,idy);
   }
}

#endif //Tissue2D_cu
