// Double-precision Gaussian-mixture log-sum-exp integration.
// Each block integrates one component under one independent scramble.
#include <cuda_runtime.h>
#include <math.h>

constexpr int threads = 128;

struct Gaussian {
    double mean[4], lower[16], inv_x[4], inv_y[4], inv_xy[16], normal[3];
};

struct LogSum {
    double peak, scaled;
    __device__ void reset(double value) {
        peak = value;
        scaled = 1.;
    }
    __device__ void add(double value) {
        if (value > peak) {
            scaled = scaled * exp(peak - value) + 1.;
            peak = value;
        } else {
            scaled += exp(value - peak);
        }
    }
    __device__ double residual(double own) const {
        return (peak - own) + log(scaled);
    }
};

__device__ double quadratic2(const double* inv, double x, double y) {
    const double a = inv[0] * x;
    const double b = inv[2] * x + inv[3] * y;
    return a*a + b*b;
}

__device__ void density(const Gaussian& g, const double* sample, double* out) {
    double d[4];
    #pragma unroll
    for (int i=0; i<4; ++i) d[i] = sample[i] - g.mean[i];
    out[0] = g.normal[0] - 0.5 * quadratic2(g.inv_x, d[0], d[1]);
    out[1] = g.normal[1] - 0.5 * quadratic2(g.inv_y, d[2], d[3]);
    double sq = 0.;
    #pragma unroll
    for (int i=0; i<4; ++i) {
        double y = 0.;
        #pragma unroll
        for (int j=0; j<=i; ++j) y += g.inv_xy[4*i+j] * d[j];
        sq += y*y;
    }
    out[2] = g.normal[2] - 0.5 * sq;
}

__global__ void integrate(const Gaussian* models, const double* normals, const int n,
                          const int cells, const int* keys, double* output) {
    const int c = blockIdx.x % cells;
    const int rep = (blockIdx.x / cells) % 4;
    const int pair = blockIdx.x / (4*cells);
    const int id = keys[c];
    const int t = threadIdx.x;
    __shared__ Gaussian group[9];
    __shared__ double partial[threads];
    const double* src = reinterpret_cast<const double*>(models + pair*cells);
    double* dst = reinterpret_cast<double*>(group);
    for (int i=t; i<cells*int(sizeof(Gaussian)/sizeof(double)); i+=threads) dst[i]=src[i];
    __syncthreads();
    const Gaussian& self=group[c];
    double sums[9]={};
    for (int m=t; m<n; m+=threads) {
        const double* e = normals + ((rep*cells+c)*n + m)*4;
        double z[4];
        #pragma unroll
        for (int i=0; i<4; ++i) {
            z[i] = self.mean[i];
            #pragma unroll
            for (int j=0; j<=i; ++j) z[i] += self.lower[4*i+j]*e[j];
        }
        double own[3];
        density(self,z,own);
        LogSum all[3], row[3], column[3];
        #pragma unroll
        for (int axis=0; axis<3; ++axis) {
            all[axis].reset(own[axis]);
            row[axis].reset(own[axis]);
            column[axis].reset(own[axis]);
        }
        for (int k=0; k<cells; ++k) {
            if (k==c) continue;
            double term[3];
            density(group[k],z,term);
            #pragma unroll
            for (int axis=0; axis<3; ++axis) {
                all[axis].add(term[axis]);
                if (keys[k]/3==id/3) row[axis].add(term[axis]);
                if (keys[k]%3==id%3) column[axis].add(term[axis]);
            }
        }
        #pragma unroll
        for (int axis=0; axis<3; ++axis) {
            sums[3*axis]   += all[axis].residual(own[axis]);
            sums[3*axis+1] += row[axis].residual(own[axis]);
            sums[3*axis+2] += column[axis].residual(own[axis]);
        }
    }
    #pragma unroll
    for (int k=0; k<9; ++k) {
        partial[t]=sums[k];
        __syncthreads();
        for (int stride=threads/2; stride>0; stride/=2) {
            if (t<stride) partial[t]+=partial[t+stride];
            __syncthreads();
        }
        if (t==0) output[blockIdx.x*9+k]=partial[0]/n;
        __syncthreads();
    }
}

extern "C" __declspec(dllexport) const char* evaluate(
    const double* packed,const double* normals,const int* ids,int pairs,int cells,int n,double* out) {
    Gaussian* models=nullptr;
    double *nodes=nullptr,*result=nullptr;
    int *keys=nullptr;
    const int blocks=pairs*cells*4;
    const size_t modelbytes=pairs*cells*sizeof(Gaussian);
    const size_t nodebytes=size_t(n)*cells*4*4*sizeof(double);
    const size_t outputbytes=blocks*9*sizeof(double);
    cudaError_t err=cudaSuccess;
    #define CHECK(operation) do { err=(operation); if(err!=cudaSuccess) goto finish; } while(0)
    CHECK(cudaMalloc(&models,modelbytes));
    CHECK(cudaMalloc(&nodes,nodebytes));
    CHECK(cudaMalloc(&keys,cells*sizeof(int)));
    CHECK(cudaMalloc(&result,outputbytes));
    CHECK(cudaMemcpy(models,packed,modelbytes,cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(nodes,normals,nodebytes,cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(keys,ids,cells*sizeof(int),cudaMemcpyHostToDevice));
    integrate<<<blocks,threads>>>(models,nodes,n,cells,keys,result);
    CHECK(cudaGetLastError());
    CHECK(cudaMemcpy(out,result,outputbytes,cudaMemcpyDeviceToHost));
finish:
    cudaFree(result);
    cudaFree(keys);
    cudaFree(nodes);
    cudaFree(models);
    return err==cudaSuccess ? nullptr : cudaGetErrorString(err);
}
