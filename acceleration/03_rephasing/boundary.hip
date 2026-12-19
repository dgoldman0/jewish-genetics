// One boundary per workgroup, one of 64 transition entries per lane.
// Tile the donor arrays for reuse. Each lane still visits donors in CPU order.
extern "C" __global__ void boundaries(const float *edges, const float *factors,
                                      int states, float *matrices) {
    __shared__ float left[32*8], right[32*8];
    const int segment = blockIdx.x, lane = threadIdx.x;
    const int row = lane >> 3, col = lane & 7;
    const float offset = factors[segment*9+row], keep = factors[segment*9+8];
    const float *base = edges + (unsigned long long)segment * states * 16;
    float value = 0.f;
    for (int first=0; first<states; first+=32) {
        int count = min(32, states-first);
        #pragma unroll
        for (int u=0; u<4; ++u) {
            int index = u*64+lane;
            if (index < count*8) {
                left[index] = base[first*8+index];
                right[index] = base[(states+first)*8+index];
            }
        }
        __syncthreads();
        #pragma unroll 8
        for (int k=0; k<count; ++k) {
            float weight = __builtin_fmaf(left[8*k+row],keep,offset);
            value = __builtin_fmaf(weight,right[8*k+col],value);
        }
        __syncthreads();
    }
    matrices[segment*64+lane] = value;
}
