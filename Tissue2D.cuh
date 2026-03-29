//
//  Tissue2D.cuh
//
//  Structure for analyzing the dynamics of variables (e.g. nai, ki)
//  as a function of PCL and APD. This structure allows the user to give
//  two APDs, one APD for set number of beats (BEATS1) and the other APD
//  for another set number of beats (BEATS2)
//
//
//  Created by Julian Landaw on 1/7/17.
//  Copyright 2016 Julian Landaw. All rights reserved.
//

#ifndef Tissue2D_cuh
#define Tissue2D_cuh

template <template<int,int> class typecell, int ncellsX, int ncellsY>
class Tissue2D
{
public:
    typecell<ncellsX, ncellsY> Cells; 
    double pcl;
    int numstimulusX;
    int numstimulusY;
    double Dx[ncellsX][ncellsY];
    double Dy[ncellsX][ncellsY];
    
    double dx, dy; 		//length of each cell in x- and y-directions
    
    double stimtime; 	// determines when the next stimulus is made
    double t_spiralwave;
    bool centerdepolarized;

    double compress_v[COMPRESSSIZEX][COMPRESSSIZEY];
    int compress_x;
    int compress_y;
    
    __host__ Tissue2D();

    __host__ Tissue2D(double _pcl, int _numstimulusX, int _numstimulusY);
    
    __host__ __device__ void iterate(const int idx, const int idy, double commondt, double t);

    __host__ __device__ void diffuse(const int idx, const int idy);
    
    __host__ __device__ void compressvoltage(const int idx, const int idy);

};

template <template<int,int> class typecell, int ncellsX, int ncellsY>
class ECGProbe
{
public:
    double posx;
    double posy;
    double posz;
    double vecsum[ncellsX][ncellsY];
    double ecgvals[BLOCKSX][BLOCKSY];
    
    __host__ ECGProbe(double _posx, double _posy, double _posz);
    
    __host__ __device__ void ECGcalc(const int idx, const int idy, Tissue2D<typecell, ncellsX, ncellsY>* h_cells);
};

#endif //Tissue2D_cuh
