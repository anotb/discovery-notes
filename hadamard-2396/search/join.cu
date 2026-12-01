// Each thread handles one relative dilation of one pair of sign rows.
extern "C" __global__ void search_pairs(
    const short* paf, const short* lower, const short* order,
    const int* first, const int* second, int pair_count, int n, int cap,
    unsigned long long* result) {
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= pair_count * n) return;
    const int pair = idx / n, r = idx % n;
    const int i = first[pair] * n, j = second[pair] * n;
    result[idx] = ~0ULL;
    for (int k = 0; k < n; ++k) {
        const int t = order[i+k];
        if (lower[i+t] + lower[j+(t+r)%n] > cap) return;
    }
    unsigned int energy = 0;
    int neighbor = 0;
    int prev = paf[i+n-1] + paf[j+(2*n-1-r)%n];
    for (int t = 0; t < n; ++t) {
        const int cur = paf[i+t] + paf[j+(t+n-r)%n];
        energy += cur*cur;
        neighbor += prev*cur;
        prev = cur;
    }
    result[idx] = ((unsigned long long)energy << 32) | (unsigned int)neighbor;
}
