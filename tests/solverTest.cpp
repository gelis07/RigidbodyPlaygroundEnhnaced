#include <vector>
#include <array>
#include <cmath>
#include <print>
constexpr int n = 2;
constexpr float sqrt2div2 = 1.414213f * 0.5f;
constexpr float magn = 1.0f;
constexpr float R = 1.0f;
constexpr float m = 1.0f;
constexpr float invm = 1.0f / m;
constexpr float e = 1.0f;
constexpr float beta = 0.2f;
constexpr float fixedDt = 0.016666f;

struct vec2
{
    float x,y;
};


std::array<vec2, n> p;
std::vector<float> I;
std::array<float, 2*n> U;
std::array<float, 2*n> Up;


void matrixMult(const float* A, const float* B, float* C, int wA, int hA, int hB)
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

void matrixAdd(float* A, const float* B, int w, int h)
{
    for(int i = 0; i < h; i++)
    {
        for(int j = 0; j < w; j++)
        {
            A[i*h+j] += B[i*h+j];
        }
    }
}

void matrixMultScalar(float* A, float c, int n)
{
    for(int i = 0; i < n; i++)
    {
        A[i] *= c;
    }
}
void transposeMatrix(const float* A, float* At, int w, int h)
{
    for(int i = 0; i < h; i++)
    {
        for(int j = 0; j < w; j++)
        {
            At[j*h+i] = A[i*w+j];
        }
    }
}
const int reps = 10;
void SolveSystem(const float* A, const float* b, float* x, int n)
{
    for(int rep = 0; rep < reps; rep++)
    {
        for(int i = 0; i < n; i++)
        {
            if(std::abs(A[i*n+i]) <= 0.0001f)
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
int main()
{
    std::vector<float> J;
    std::vector<float> C;
    //Initialising scene.
    p[0] = {1, 0};
    p[1] = {-1, 0};

    U[0] = -magn;
    U[1] = 0.0f;

    U[2] = magn;
    U[3] = 0.0f;
    // p[0] = {0.9, 0.9};
    // p[1] = {-0.9,  0.9};
    // p[2] = {0.9,  -0.9};
    // p[3] = {-0.9,  -0.9};

    // U[0] = -sqrt2div2*magn;
    // U[1] = -sqrt2div2*magn;

    // U[2] = sqrt2div2*magn;
    // U[3] = -sqrt2div2*magn;

    // U[4] = -sqrt2div2*magn;
    // U[5] = sqrt2div2*magn;

    // U[6] = sqrt2div2*magn; 
    // U[7] = sqrt2div2*magn;

    //Collision detection.
    int s = 0;
    for(int i = 0; i < n; i++)
    {
        for(int j = i+1; j < n; j++)
        {
            float radSum =  2.0f * R;
            float magnSqr = (p[i].y - p[j].y) * (p[i].y - p[j].y) + (p[i].x - p[j].x) * (p[i].x - p[j].x);
            if(radSum*radSum >= magnSqr)
            {
                //Collision!
                I.push_back(0);
                vec2 norm;
                norm.x = p[i].x - p[j].x;
                norm.y = p[i].y - p[j].y;
                float magn = std::sqrt(norm.x*norm.x + norm.y*norm.y);
                norm.x /= magn;
                norm.y /= magn;
                C.push_back(std::abs(radSum - magn));
                int start = J.size();
                J.resize(J.size() + 2*n, 0);
                J[start + 2*i] = norm.x;
                J[start + 2*i+1] = norm.y;
                J[start + 2*j] = -norm.x;
                J[start + 2*j+1] = -norm.y;
                s++;
            }
        }
    }
    for(int i = 0; i < s; i++)
    {
        for(int j = 0; j < 2*n; j++)
        {
            std::print("J[{}][{}]={} ", i, j, J[i*2*n+j]);
        }
        std::print("\n");
    }

    //Setting up matrices for jacobi.
    std::vector<float> b;
    b.resize(s);
    matrixMult(J.data(), U.data(), b.data(), s, 2*n, 1);
    matrixMultScalar(b.data(), -2.0f, s);
    matrixMultScalar(C.data(), beta / fixedDt, s);
    matrixAdd(b.data(), C.data(), s, 1);
    std::vector<float> Ain;
    Ain.resize(s*2*n);
    std::vector<float> Minv;
    Minv.resize(4*n*n);
    for(int i = 0; i < 2*n; i++)
    {
        Minv[i*2*n + i] = invm;
    }
    matrixMult(J.data(), Minv.data(), Ain.data(), s, 2*n, 2*n);
    std::vector<float> Jt;
    Jt.resize(s*2*n);
    transposeMatrix(J.data(), Jt.data(), 2*n, s);
    for(int i = 0; i < 2*n; i++)
    {
        for(int j = 0; j < s; j++)
        {
            std::print("Jt[{}][{}]={} ", i, j, Jt[i*s+j]);
        }
        std::print("\n");
    }

    std::vector<float> A;
    A.resize(s*s);
    matrixMult(Ain.data(), Jt.data(), A.data(), s, 2*n, s);
    for(int i = 0; i < s; i++)
    {
        std::println("b[{}] = {}", i, b[i]);
        for(int j = 0; j < s; j++)
        {
            std::println("A[{}][{}] = {}", i, j, A[i*s+j]);
        }
    }

    SolveSystem(A.data(), b.data(), I.data(), s);
    for(int i = 0; i < s; i++)
        std::println("I={}", I[i]);

    std::vector<float> ImpCoef;
    ImpCoef.resize(2*n*s);
    matrixMult(Minv.data(), Jt.data(), ImpCoef.data(), 2*n, 2*n, s);
    std::vector<float> final;
    final.resize(2*n);
    matrixMult(ImpCoef.data(), I.data(), final.data(), 2*n, s, 1);
    matrixAdd(U.data(), final.data(), 2*n, 1);
    for(int i = 0; i < 2*n; i++)
        std::println("U[{}]={}", i, U[i]);
}