#include <array>
#include <print>
#include <vector>
struct jacobianStruct
{
    int i1,i2;
    std::array<float, 6> data;
};

void matrixMultMinvJt(const jacobianStruct* J, const float* A, float* C, int n, int dA)
{
    for(int i = 0; i < n; i++)
    {
        for(int k = 0; k < 3; k++)
            C[(J[i].i1*3+k)*n+i]=J[i].data[k]*A[J[i].i1*3+k];
        for(int k = 3; k < 6; k++)
            C[(J[i].i2*3+(k-3))*n+i]=J[i].data[k]*A[J[i].i2*3+(k-3)];
    }
}


int main()
{
    int n = 6;
    std::vector<jacobianStruct> jac;
    jac.push_back({1, 2,{1,2,3,4,5,6}});
    jac.push_back({3, 5,{1,2,3,4,5,6}});
    jac.push_back({1, 4,{1,2,3,4,5,6}});

    std::vector<float> U;
    U.resize(3*n*jac.size());

    for(int i = 0; i < U.size(); i++)
        U[i] = i;

    std::vector<float> C;
    C.resize(jac.size()*3*n, 0.0f);

    matrixMultMinvJt(jac.data(), U.data(), C.data(), jac.size(), 3*n);
    for(int i = 0; i < 3*n; i++)
    {
        for(int j = 0; j < jac.size();j++)
        {
            std::print("{} ", C[i*jac.size()+j]);
        }
        std::println();
    }
}