#pragma once
#include <cmath>



struct vec 
{
    float x,y;
};

/*
    this is a 2D physics engine, so its gonna give one scalar that represents
    a vector with only a coefficient in the z axis with the given scalar.
*/
inline float veccross(vec a, vec b)
{
    return a.x*b.y-a.y*b.x;
}


inline void matrixMult(const float* A, const float* B, float* C, int wA, int hA, int hB)
{
    // A: wA x hA
    // B: hA x hB
    // C: wA x hB
    for(int i = 0; i < wA; i++)
    {
        for(int j = 0; j < hB; j++)
        {
            float sum = 0.0f;

            for(int k = 0; k < hA; k++)
            {
                sum += A[i * hA + k] * B[k * hB + j];
            }

            C[i * hB + j] = sum;
        }
    }
}
inline void matrixMultDiagS(const float* A, const float* D, float* C, int wA, int hA, int nD)
{
    for(int i = 0; i < wA; i++)
    {
        for (int j = 0; j < nD; j++) 
            C[i*nD+j] = A[i*hA+j] * D[j];
    }
}

inline void matrixMultDiagF(const float* D, const float* B, float*C, int nD, int hB)
{
    for(int i = 0; i < nD; i++)
    {
        for (int j = 0; j < hB; j++) 
            C[i*hB+j] = D[i] * B[i*hB+j];
    }
}
inline void matrixAdd(float* A, const float* B, int w, int h)
{
    for(int i = 0; i < h; i++)
    {
        for(int j = 0; j < w; j++)
        {
            A[i*w+j] += B[i*w+j];
        }
    }
}

inline void matrixMultScalar(float* A, float c, int n)
{
    for(int i = 0; i < n; i++)
    {
        A[i] *= c;
    }
}
inline void transposeMatrix(const float* A, float* At, int w, int h)
{
    for(int i = 0; i < h; i++)
    {
        for(int j = 0; j < w; j++)
        {
            At[j*h+i] = A[i*w+j];
        }
    }
}

struct multiplier
{
    float* x;
    float* max;
    float* min;
};

inline float clamp(float x, float min, float max)
{
    return std::min(max, std::max(x, min));
}

const int reps = 20;
inline void SolveSystem(const float* A, const float* b, multiplier mult, int n)
{
    for(int rep = 0; rep < reps; rep++)
    {
        for(int i = 0; i < n; i++)
        {
            if(std::abs(A[i*n+i]) <= 1e-8f)
            {
                mult.x[i] = 0.0f;
                continue;
            }
            float sum = 0.0f;
            for(int j = 0; j < n; j++)
            {
                if(i != j)
                    sum += mult.x[j] * A[i*n+j];
            }
            mult.x[i] = clamp((b[i] - sum) / A[i*n+i], mult.min[i], mult.max[i]);
        }
    }
}
inline void SolveSystemNotClamped(const float* A, const float* b, float* x, int n)
{
    for(int rep = 0; rep < reps; rep++)
    {
        for(int i = 0; i < n; i++)
        {
            if(std::abs(A[i*n+i]) <= 1e-8f)
            {
                x[i] = 0.0f;
                continue;
            }
            float sum = 0.0f;
            for(int j = 0; j < n; j++)
            {
                if(i != j)
                    sum += x[j] * A[i*n+j];
            }
            x[i] = (b[i] - sum) / A[i*n+i];
        }
    }
}
