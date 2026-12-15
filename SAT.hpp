#pragma once
#include <vector>
#include "vecMath.hpp"

struct edge
{
    vec max,v1,v2;
};

struct colisionResolution
{
    std::vector<vec> points;
    std::vector<float> depths;
};
float vecdot(vec v1, vec v2);
void getCollisionAxis(const vec* points, int n, vec* axis, int* naxis);
bool testCollision(vec* pointsA, int nA, vec* pointsB, int nB, vec* axis, int naxis);
//points is an array of vec with 4 elements. Two points for the edge of one object and two points for the edge of the other object.
bool overlap(vec* points, vec axis);
bool getMTV(vec* pointsA, int nA, vec* pointsB, int nB, vec* axis, int naxis, vec* mtv, vec* normOut = nullptr, float* depthOut = nullptr);

edge getObjectFeatures(vec* points, int n, vec norm);
std::vector<vec> clip(vec v1, vec v2, vec n, float o);
colisionResolution getContactPoints(vec* pointsA, int nA, vec* pointsB, int nB, vec n);

