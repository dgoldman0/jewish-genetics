// Two contiguous panels with the same row order. The second keeps transversions only.
extern "C" __global__ void pack(const unsigned char *g, const float *h, const int *tv,
                                 float *mask, float *code, float *weight,
                                 int rows, int sites, int ntv, int width, int thin) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= rows * (width + thin)) return;
    bool subset = i >= rows * width;
    int k = subset ? thin : width;
    int j = subset ? i - rows * width : i;
    int p = j % k;
    if (p >= (subset ? ntv : sites)) {
        mask[i] = code[i] = weight[i] = 0.f;
        return;
    }
    int site = subset ? tv[p] : p;
    int x = g[(j/k) * sites + site];
    bool called = x != 3;
    mask[i] = called ? 1.f : 0.f;
    code[i] = called ? float(x-1) : 0.f;
    weight[i] = called ? h[site] : 0.f;
}
