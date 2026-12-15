#pragma once
#include <vector>
#include "collisions.hpp"

void applyGravity(Rectangles& cs, int n, float dt);
void updatePositions(Rectangles& cs, int n, float dt);

std::vector<float> createBVector(const std::vector<jacobianStruct>& J, const Rectangles& cs, const std::vector<float>& C, int s, float e);
std::vector<float> createMinvVector(const Rectangles& cs, int n, int compN);
std::vector<float> createAinMatrix(const std::vector<jacobianStruct>& J, const std::vector<float>& Minv, int s, int dof);
std::vector<float> createAMatrix(const std::vector<jacobianStruct>& J, const std::vector<float>& Ain, int s, int dof);
std::vector<float> solveImpulses(const std::vector<float>& A, const std::vector<float>& b, collisionDetectionData& colDetection, int s);
std::vector<float> createImpCoefMatrix(const std::vector<jacobianStruct>& J, const std::vector<float>& Minv, int s, int dof);
void applyImpulses(Rectangles& cs, const std::vector<float>& ImpCoef, const std::vector<float>& I, int s, int dof);

void CollisionResolution(collisionDetectionData& colDetection, Rectangles& cs, int n, int compN, float e);
