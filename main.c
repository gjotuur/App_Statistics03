#include <stdio.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
#include <stdlib.h>
#include <openssl/rand.h>
#include <string.h>
#include <stdbool.h>
#include <stdarg.h>

//compilation gcc main.c -o as3.exe -IC:/msys64/mingw64/include -LC:/msys64/mingw64/lib -lcrypto -lssl

typedef struct{
    uint64_t size;
    double* samples;
}stat_sample_t;

typedef struct{
    uint64_t size;
    double* x_samples;
    double* y_samples;
}stat_double_sample_t;

typedef enum {
    Dependent_Mult = 0,
    Dependent_Add  = 1,
} sample2d_type_t;

double* get_rands(uint64_t size);
double get_rand_01();
int cmp_double(const void* a, const void* b);

stat_sample_t* Get_Sample(uint64_t size, double lambda);
stat_sample_t* Copy_Sample(stat_sample_t* s1);
void Clear_Samples(stat_sample_t* first, ...);
void Init_Sample(stat_sample_t* s, uint64_t size);

double F_Phi(double z);
double Find_Z_normal(double gamma, double epsilon);

bool EmptyBlocks_criteria(stat_sample_t* X, stat_sample_t* Y, double gamma, double epsilon);
void Run_EmptyBlocks_Tests(double lambda_x, double lambda_y, double gamma);

stat_double_sample_t* Get_Double_Sample(uint64_t n, sample2d_type_t type);
void Clear_Double_Sample(stat_double_sample_t* s);
void Run_Independence_Tests(sample2d_type_t type, double gamma);


int main(){
    Run_EmptyBlocks_Tests(1.0, 1.0, 0.05);
    Run_EmptyBlocks_Tests(1.0, 1.2, 0.05);

    Run_Independence_Tests(Dependent_Add, 0.05);
    Run_Independence_Tests(Dependent_Mult, 0.05);

    return 0;
}

double* get_rands(uint64_t size){

    if(size > 1e+10 || size == 0){
        printf("\nInsufficient size given, generation impossible, check the parameters");
        return NULL;
    }

    double* rands = malloc(size * sizeof(double));
    uint64_t* raw = malloc(size * sizeof(uint64_t));

    if(rands == NULL || raw == NULL){
        printf("\nMemory error, rands not generated");
        free(rands);
        free(raw);
        return NULL;
    }

    RAND_bytes((unsigned char*)raw, size*sizeof(uint64_t));

    for(uint64_t i = 0; i < size ; i++){
        rands[i] = (double)raw[i] / (double)UINT64_MAX;
    }

    free(raw);

    return rands;
}

double get_rand_01(){
    uint64_t value;

    RAND_bytes((unsigned char*)&value, sizeof(value));
    return (double)value / (double)UINT64_MAX;
}

int cmp_double(const void* a, const void* b){
    double da = *(const double*)a;
    double db = *(const double*)b;

    return (da > db) - (da < db);
}

stat_sample_t* Get_Sample(uint64_t size, double lambda){
    if(lambda < 0) return NULL;

    stat_sample_t* sample = malloc(sizeof(stat_sample_t));

    sample->size = size;
    sample->samples = get_rands(size);
    if(sample->samples == NULL) return NULL;

    for(uint64_t i = 0; i < size; i++){
        double current = sample->samples[i];
        if(current < 1e-15) current = 1e-15;
        sample->samples[i] = 1.0 - exp(-lambda * current);
    }

    return sample;
}

stat_sample_t* Copy_Sample(stat_sample_t* s1){

    if(s1 == NULL) return NULL;

    stat_sample_t* s2 = malloc(sizeof(stat_sample_t));
    if(s2 == NULL) return NULL;
    
    Init_Sample(s2, s1->size);
    if(s2->samples == NULL){
        free(s2);
        return NULL;
    }

    memcpy(s2 -> samples, s1 -> samples, s1->size * sizeof(double));

    return s2;
}

void Init_Sample(stat_sample_t* s, uint64_t size){
    s->size = size;
    s->samples = calloc(s->size,sizeof(double));
}

void Clear_Samples(stat_sample_t* first, ...){
    if(first == NULL) return;

    va_list args;
    va_start(args, first);

    stat_sample_t* stream = first;

    while(stream != NULL){
        if(stream->samples != NULL){
            free(stream->samples);
            stream->samples = NULL;
        }
        free(stream);

        stream = va_arg(args, stat_sample_t*);
    }

    va_end(args);
}

double F_Phi(double z) {
    return 0.5 * (1.0 + erf(z / sqrt(2.0)));
}

double Find_Z_normal(double gamma, double epsilon){
    double target = 1.0 - gamma;
    double low = -10.0, high = 10.0, mid = 0.0;

    for (int i = 0; i < 200; i++) {
        mid = (low + high) / 2.0;
        if (F_Phi(mid) < target) low = mid;
        else high = mid;
        if ((high - low) < epsilon) break;
    }
    return mid;
}

bool EmptyBlocks_criteria(stat_sample_t* X, stat_sample_t* Y, double gamma, double epsilon) {
    uint64_t n = X->size;
    uint64_t m = Y->size;

    double rho = (double)m / (double)n;

    stat_sample_t* X_copy = Copy_Sample(X);
    stat_sample_t* Y_copy = Copy_Sample(Y);


    double* Xs = X_copy->samples;
    double* Ys = Y_copy->samples;

    qsort(Xs, n, sizeof(double), cmp_double);
    qsort(Ys, m, sizeof(double), cmp_double);

    uint64_t alpha0 = 0;
    uint64_t y_idx = 0;

    for (uint64_t i = 0; i <= n; i++) {
        double lo = (i == 0) ? -INFINITY : Xs[i - 1];
        double hi = (i == n) ?  INFINITY : Xs[i];

        while (y_idx < m && Ys[y_idx] <= lo) y_idx++;

        if (y_idx >= m || Ys[y_idx] > hi) alpha0++;
    }

    double z_g  = Find_Z_normal(gamma, epsilon);
    double threshold = (double)n / (1.0 + rho) + sqrt((double)n) * (rho / pow(1.0 + rho, 1.5)) * z_g;

    free(Xs);
    free(Ys);

    free(X_copy);
    free(Y_copy);

    return ((double)alpha0 <= threshold);
}

void Run_EmptyBlocks_Tests(double lambda_x, double lambda_y, double gamma) {
    uint64_t n_sizes[] = {500,  5000,  50000};
    uint64_t m_sizes[] = {1000, 10000, 100000};
    uint64_t tests = 3;

    printf("\nEmpty Blocks test (lambda_x = %.2f, lambda_y =%.2f)\n", lambda_x, lambda_y);

    for (uint64_t i = 0; i < tests; i++) {
        stat_sample_t* X = Get_Sample(n_sizes[i], lambda_x);
        stat_sample_t* Y = Get_Sample(m_sizes[i], lambda_y);

        bool result = EmptyBlocks_criteria(X, Y, gamma, 1e-7);

        printf("n=%6llu m=%7llu | %s\n",n_sizes[i], m_sizes[i], result ? "Passed" : "Not passed");

        Clear_Samples(X, Y, NULL);
    }
    printf("\n");
}

typedef struct { double x; double y; } xy_t;

int cmp_xy(const void* a, const void* b) {
    double da = ((xy_t*)a)->x;
    double db = ((xy_t*)b)->x;
    return (da > db) - (da < db);
}


uint64_t* Get_Ranks_V(const stat_double_sample_t* sample) {
    uint64_t n = sample->size;

    xy_t* xy = malloc(n * sizeof(xy_t));
    if (xy == NULL) return NULL;

    for (uint64_t i = 0; i < n; i++) {
        xy[i].x = sample->x_samples[i];
        xy[i].y = sample->y_samples[i];
    }
    qsort(xy, n, sizeof(xy_t), cmp_xy);

    uint64_t* V = malloc(n * sizeof(uint64_t));
    if (V == NULL) { free(xy); return NULL; }

    for (uint64_t i = 0; i < n; i++) {
        uint64_t rank = 1;
        for (uint64_t j = 0; j < n; j++) {
            if (xy[j].y < xy[i].y) rank++;
        }
        V[i] = rank;
    }

    free(xy);
    return V;
}

bool Spearman_criteria(const stat_double_sample_t* sample, double gamma, double epsilon) {
    uint64_t n = sample->size;
    uint64_t* V = Get_Ranks_V(sample);
    if (V == NULL) return false;

    double sum = 0.0;
    for (uint64_t i = 0; i < n; i++) {
        double diff = (double)(i + 1) - (double)V[i];
        sum += diff * diff;
    }

    double rho = 1.0 - (6.0 * sum) / ((double)n * ((double)n*(double)n - 1.0));

    double z_g = Find_Z_normal(gamma / 2.0, epsilon);
    double threshold = z_g / sqrt((double)n);

    free(V);
    return (fabs(rho) < threshold);
}

bool Kendall_criteria(const stat_double_sample_t* sample, double gamma, double epsilon) {
    uint64_t n = sample->size;
    uint64_t* V = Get_Ranks_V(sample);
    if (V == NULL) return false;

    // Рахуємо N = кількість concordant пар
    uint64_t N = 0;
    for (uint64_t i = 0; i < n; i++)
        for (uint64_t j = i + 1; j < n; j++)
            if (V[j] > V[i]) N++;

    double tau = (4.0 * (double)N) / ((double)n * ((double)n - 1.0)) - 1.0;

    double z_g = Find_Z_normal(gamma / 2.0, epsilon);
    double threshold = (2.0 * z_g) / (3.0 * sqrt((double)n));

    free(V);
    return (fabs(tau) < threshold);
}

stat_double_sample_t* Get_Double_Sample(uint64_t n, sample2d_type_t type) {

    stat_double_sample_t* s = malloc(sizeof(stat_double_sample_t));
    if (s == NULL) return NULL;

    s->size = n;
    s->x_samples = get_rands(n);
    s->y_samples = malloc(n * sizeof(double));

    if (s->x_samples == NULL || s->y_samples == NULL) {
        free(s->x_samples); free(s->y_samples); free(s);
        return NULL;
    }

    double* eta = get_rands(n);
    if (eta == NULL) {
        free(s->x_samples); free(s->y_samples); free(s);
        return NULL;
    }

    for (uint64_t i = 0; i < n; i++) {
        double ksi  = s->x_samples[i];
        double eta_i = 2.0 * eta[i] - 1.0;

        switch(type) {
            case Dependent_Mult: s->y_samples[i] = ksi * eta_i; break;
            case Dependent_Add:  s->y_samples[i] = ksi + eta_i; break;
        }
    }

    free(eta);
    return s;
}

void Clear_Double_Sample(stat_double_sample_t* s) {
    if (s == NULL) return;
    free(s->x_samples);
    free(s->y_samples);
    free(s);
}

void Run_Independence_Tests(sample2d_type_t type, double gamma) {
    uint64_t sizes[] = {500, 5000, 50000};
    uint64_t tests = 3;

    const char* type_name = (type == Dependent_Mult) ? "Y = eta * ksi" : "Y = eta + ksi";
    printf("Independence Tests (%s)\n", type_name);
    printf("%-10s | %-15s | %-15s\n", "n", "Spearman", "Kendall");
    printf("\n");

    for (uint64_t i = 0; i < tests; i++) {
        stat_double_sample_t* s = Get_Double_Sample(sizes[i], type);

        bool sp = Spearman_criteria(s, gamma, 1e-7);
        bool kn = Kendall_criteria(s, gamma, 1e-7);

        printf("n=%5llu | %-15s | %-15s\n",sizes[i],sp ? "Passed" : "Not passed", kn ? "Passed" : "Not passed");

        Clear_Double_Sample(s);
    }
    printf("\n");
}


//NULL