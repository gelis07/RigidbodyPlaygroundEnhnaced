#include "solver.hpp"
#include "collisions.hpp"
#include "debugInfo.hpp"
#include "vecMath.hpp"
#include <chrono>

/*
    Ο επιλυτής χρειάζεται ένα vector Αinv που είναι διαγώνιο,
    το A, χ και b φυσιολογικά (δήλαδη n*n και n διανύσματα).
*/

void applyGravity(Rectangles& cs, int n, float dt)
{
    for (int i = 0; i < n; i++)
    {
        if (cs.invMass[i] == 0.0f)
            continue;
        cs.u[i].y += g * dt;
    }
}

void updatePositions(Rectangles& cs, int n, float dt)
{
    for (int i = 0; i < n; i++)
    {
        if (cs.invMass[i] == 0.0f)
            continue;
        cs.p[i].x += cs.u[i].x * dt;
        cs.p[i].y += cs.u[i].y * dt;
        cs.q[i] += cs.u[i].w * dt;
    }
}

std::vector<float> createBVector(const std::vector<jacobianStruct>& J, const Rectangles& cs, const std::vector<float>& C, int s, float e)
{
    std::vector<float> b(s, 0.0f);
    matrixMultJacA(J.data(), reinterpret_cast<const float*>(cs.u.data()), b.data(), s, 1);
    matrixMultScalar(b.data(), -(1.0f + e), s);
    matrixAdd(b.data(), C.data(), s, 1);
    return b;
}

std::vector<float> createMinvVector(const Rectangles& cs, int n, int compN)
{
    std::vector<float> Minv(compN * n, 0.0f);
    for (int i = 0; i < n; i++)
    {
        Minv[compN * i] = cs.invMass[i];
        Minv[compN * i + 1] = cs.invMass[i];
        Minv[compN * i + 2] = cs.invInertia[i];
    }
    return Minv;
}

std::vector<float> solveImpulses(const std::vector<float>& A, const std::vector<float>& b, collisionDetectionData& colDetection, int s)
{
    std::vector<float> I(s, 0.0f);
    SolveSystem(A.data(), b.data(), {I.data(), colDetection.max.data(), colDetection.min.data()}, s);
    return I;
}

void applyImpulses(Rectangles& cs, const std::vector<float>& ImpCoef, const std::vector<float>& I, int s, int dof)
{
    std::vector<float> finalVel(dof, 0.0f);
    matrixMult(ImpCoef.data(), I.data(), finalVel.data(), dof, s, 1);
    matrixAdd(reinterpret_cast<float*>(cs.u.data()), finalVel.data(), dof, 1);
}

void CollisionResolution(collisionDetectionData& colDetection, Rectangles& cs, int n, int compN, float e)
{
    int s = static_cast<int>(colDetection.constraints.size());
    if (s == 0)
        return;

    int dof = compN * n;
    const std::vector<float>& C = colDetection.constraints;
    const std::vector<jacobianStruct>& J = colDetection.jacobian;

    auto startMatrixBuild = std::chrono::steady_clock::now();
    std::vector<float> b = createBVector(J, cs, C, s, e);
    std::vector<float> Minv = createMinvVector(cs, n, compN);
    std::vector<float> Ain(s * dof, 0.0f);
    matrixMultJacMinv(J.data(), Minv.data(), Ain.data(), s, dof);
    std::vector<float> A(s * s, 0.0f);
    matrixMultJactAin(J.data(), Ain.data(), A.data(), s, dof);

    //The solver requires this, to make the iterations faster and more SIMD friendly.
    std::vector<float> AinvDiag(s);
    for(int i = 0 ; i < s; i++)
        AinvDiag[i] = 1.0f / A[i*s+i];

    
    auto endMatrixBuild = std::chrono::steady_clock::now();
    std::vector<float> I(s, 0.0f);

    
    SolveSystem(A.data(), b.data(), {I.data(), colDetection.max.data(), colDetection.min.data()}, s);
    auto solveMatrixEnd = std::chrono::steady_clock::now();

    ss << "Build matrices: " << std::chrono::duration<float, std::milli>(endMatrixBuild - startMatrixBuild).count() << '\n';
    ss << "Solve system: " << std::chrono::duration<float, std::milli>(solveMatrixEnd - endMatrixBuild).count() << '\n';

    std::vector<float> ImpCoef(dof * s, 0.0f);
    matrixMultMinvJt(J.data(), Minv.data(), ImpCoef.data(), s, dof);
    applyImpulses(cs, ImpCoef, I, s, dof);
}
