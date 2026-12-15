#include "collisions.hpp"
#include "SAT.hpp"
#include "vecMath.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <raylib.h>
#include "debugInfo.hpp"

constexpr float mew = 1.0f;

void computeRectangleVertices(const vec& pos, const vec& halfSize, float angle, vec* outVertices)
{
    float costheta = std::cos(angle);
    float sintheta = std::sin(angle);

    outVertices[0].x = -halfSize.x * costheta + halfSize.y * sintheta + pos.x;
    outVertices[0].y =  halfSize.x * sintheta + halfSize.y * costheta + pos.y;

    outVertices[1].x =  halfSize.x * costheta + halfSize.y * sintheta + pos.x;
    outVertices[1].y = -halfSize.x * sintheta + halfSize.y * costheta + pos.y;

    outVertices[2].x =  halfSize.x * costheta - halfSize.y * sintheta + pos.x;
    outVertices[2].y = -halfSize.x * sintheta - halfSize.y * costheta + pos.y;

    outVertices[3].x = -halfSize.x * costheta - halfSize.y * sintheta + pos.x;
    outVertices[3].y =  halfSize.x * sintheta - halfSize.y * costheta + pos.y;
}

void computeAllVertices(const Rectangles& cs, int n, vec* points)
{
    for (int i = 0; i < n; i++)
    {
        computeRectangleVertices(cs.p[i], cs.s[i], cs.q[i], points + 4 * i);
    }
}

void combineAxes(const vec* axisA, int nAxisA, const vec* axisB, int nAxisB, vec* combinedAxes)
{
    std::memcpy(combinedAxes, axisA, nAxisA * sizeof(vec));
    std::memcpy(combinedAxes + nAxisA, axisB, nAxisB * sizeof(vec));
}

bool detectPairCollision(const vec* pointsA, const vec* pointsB, const vec* axisA, int nAxisA, vec& outNorm, colisionResolution& outContacts)
{
    std::array<vec, 4> axisB{};
    int nAxisB = 0;
    getCollisionAxis(pointsB, 4, axisB.data(), &nAxisB);

    std::array<vec, 8> axis{};
    combineAxes(axisA, nAxisA, axisB.data(), nAxisB, axis.data());

    vec mtv{};
    float mtvDepth = 0.0f;
    if (!getMTV(const_cast<vec*>(pointsA), 4, const_cast<vec*>(pointsB), 4, axis.data(), nAxisA + nAxisB, &mtv, &outNorm, &mtvDepth))
        return false;

    outContacts = getContactPoints(const_cast<vec*>(pointsA), 4, const_cast<vec*>(pointsB), 4, outNorm);
    return true;
}

float computeMaxFriction(float invMassA, float invMassB)
{
    return mew / std::max(invMassA, invMassB) * g;
}

vec computeContactTangent(vec norm, int contactIndex)
{
    if (contactIndex == 0)
        return {norm.y, -norm.x};
    return {-norm.y, norm.x};
}

jacobianStruct buildJacobianRow(int i1, int i2, vec ra, vec rb, vec dir)
{
    jacobianStruct row{};
    row.i1 = i1;
    row.i2 = i2;
    row.data[0] = dir.x;
    row.data[1] = dir.y;
    row.data[2] = veccross(ra, dir);
    row.data[3] = -dir.x;
    row.data[4] = -dir.y;
    row.data[5] = -veccross(rb, dir);
    return row;
}

void addContactConstraints(collisionDetectionData& data, float depth, float maxFriction)
{
    data.constraints.push_back(depth * beta / fixedDt);
    data.constraints.push_back(0.0f);

    data.min.push_back(0.0f);
    data.min.push_back(-maxFriction);

    data.max.push_back(INFINITY);
    data.max.push_back(maxFriction);
}

void addContactJacobian(collisionDetectionData& data, int i, int j, vec contactPoint, vec posA, vec posB, vec norm, int contactIndex)
{
    vec t = computeContactTangent(norm, contactIndex);

    /*
        Σημείωση: αφού είναι 2D απλά θα χρησιμοποιήσω 1 float για την στροφή που θα αντιστοιχεί στον συντελεστή του z
        δεν χρειάζεται να χρησιμοποιώ 3D διανύσματα που θα χρησιμοποιούν τζάμπα χώρο. Απλά να θυμηθώ να το χρησιμοποιώ ανάλογα
        στους επόμενους υπολογισμούς
    */
    vec ra = {posA.x - contactPoint.x, posA.y - contactPoint.y};
    vec rb = {posB.x - contactPoint.x, posB.y - contactPoint.y};

    data.jacobian.push_back(buildJacobianRow(i, j, ra, rb, norm));
    data.jacobian.push_back(buildJacobianRow(i, j, ra, rb, t));
}

void processPairContacts(collisionDetectionData& data, int i, int j, const Rectangles& cs, const colisionResolution& contacts, vec norm)
{
    float maxFriction = computeMaxFriction(cs.invMass[i], cs.invMass[j]);
    for (int p = 0; p < static_cast<int>(contacts.points.size()); p++)
    {
        addContactConstraints(data, contacts.depths[p], maxFriction);
        addContactJacobian(data, i, j, contacts.points[p], cs.p[i], cs.p[j], norm, p);
    }
}

collisionDetectionData collisionDetection(vec* points, int n, int compN, Rectangles& cs)
{
    collisionDetectionData data;

    auto start = std::chrono::steady_clock::now();

    for (int i = 0; i < n; i++)
    {
        std::array<vec, 4> axisA{};
        int nAxisA = 0;
        getCollisionAxis(points + 4 * i, 4, axisA.data(), &nAxisA);

        for (int j = i + 1; j < n; j++)
        {
            vec norm{};
            colisionResolution contacts;
            if (detectPairCollision(points + 4 * i, points + 4 * j, axisA.data(), nAxisA, norm, contacts))
            {
                processPairContacts(data, i, j, cs, contacts, norm);
            }
        }
    }

    auto end = std::chrono::steady_clock::now();
    ss << "Collision detection time: " << std::chrono::duration<float, std::milli>(end - start).count() << '\n';

    return data;
}



void matrixMultJacA(const jacobianStruct* J, const float* A, float* C, int n, int hA)
{
    for(int i = 0; i < n; i++)
    {
        float sum = 0.0f;
        for(int j = 0; j < 3; j++)
            sum += J[i].data[j] * A[J[i].i1*3+j];
        for(int j = 3; j < 6; j++)
            sum += J[i].data[j] * A[J[i].i2*3+(j-3)];
        C[i] = sum;
    }
}

void matrixMultJactAin(const jacobianStruct* J, const float* A, float* C, int n, int hA)
{
    for (int i = 0; i < n; i++)
    {
        for(int j = 0; j < n; j++)
        {
            float sum = 0.0f;
            for(int k = 0; k < 3; k++)
                sum+= A[i*hA+3*J[j].i1+k] * J[j].data[k];
            for(int k = 3; k < 6; k++)
                sum+= A[i*hA+3*J[j].i2+(k-3)] * J[j].data[k];

            C[i*n+j] = sum;
        }
    }
}

void matrixMultJacMinv(const jacobianStruct* J, const float* A, float* C, int n, int hA)
{
    for(int i = 0; i < n; i++)
    {
        for(int j = 0; j < 3; j++)
            C[i*hA+J[i].i1*3+j] = J[i].data[j]*A[J[i].i1*3+j];
        for(int j = 3; j < 6; j++)
            C[i*hA+J[i].i2*3+j-3] = J[i].data[j]*A[J[i].i2*3+(j-3)];
    }
}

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
