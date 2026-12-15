#pragma once
#include <array>
#include <vector>
#include "vecMath.hpp"
#include "SAT.hpp"

struct Color;
constexpr float g = 100.0f*9.80665f;
constexpr float beta = 0.3f;
constexpr float fixedDt = 1.0f / 60.0f;


//καθε id έχει 3 floats.
struct jacobianStruct
{
    int i1,i2;
    std::array<float, 6> data;
};


struct velStruct
{
    float x,y;
    float w;
};

//SoA, Structures of Arrays.
struct Rectangles
{
    std::vector<velStruct> u;
    std::vector<vec> p;
    std::vector<float> q;
    std::vector<vec> s;
    std::vector<float> invMass;
    std::vector<float> invInertia;
    std::vector<Color> color;
};

struct collisionDetectionData
{
    std::vector<float> constraints;
    std::vector<jacobianStruct> jacobian;
    //constraints for impulses in SoA
    std::vector<float> min;
    std::vector<float> max;
};


void matrixMultJacA(const jacobianStruct* J, const float* A, float* C, int n, int hA);
void matrixMultJacMinv(const jacobianStruct* J, const float* M, float* C, int n, int nM);
void matrixMultJactAin(const jacobianStruct* J, const float* A, float* C, int n, int hA);
void matrixMultMinvJt(const jacobianStruct* J, const float* A, float* C, int n, int dA);

void computeRectangleVertices(const vec& pos, const vec& halfSize, float angle, vec* outVertices);
void computeAllVertices(const Rectangles& cs, int n, vec* points);
void combineAxes(const vec* axisA, int nAxisA, const vec* axisB, int nAxisB, vec* combinedAxes);
bool detectPairCollision(const vec* pointsA, const vec* pointsB, const vec* axisA, int nAxisA, vec& outNorm, colisionResolution& outContacts);
float computeMaxFriction(float invMassA, float invMassB);
vec computeContactTangent(vec norm, int contactIndex);
jacobianStruct buildJacobianRow(int i1, int i2, vec ra, vec rb, vec dir);
void addContactConstraints(collisionDetectionData& data, float depth, float maxFriction);
void addContactJacobian(collisionDetectionData& data, int i, int j, vec contactPoint, vec posA, vec posB, vec norm, int contactIndex);
void processPairContacts(collisionDetectionData& data, int i, int j, const Rectangles& cs, const colisionResolution& contacts, vec norm);
collisionDetectionData collisionDetection(vec* points, int n, int compN, Rectangles& cs);
