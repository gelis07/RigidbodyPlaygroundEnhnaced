#include <iostream>
#include <cmath>
#include <cstdlib>
#include <string.h>

struct vec 
{
    float x,y;
};
float vecdot(vec v1, vec v2)
{
    return v1.x * v2.x + v1.y*v2.y;
}

bool overlap(vec* pointsA, int nA, vec* pointsB, int nB, vec axis)
{
    float minA = vecdot(pointsA[0], axis), maxA = minA;
    for(int i = 1; i < nA; i++)
    {
        float pj = vecdot(pointsA[i], axis);
        if(pj < minA) minA = pj;
        if(pj > maxA) maxA = pj;
    }

    float minB = vecdot(pointsB[0], axis), maxB = minB;
    for(int i = 1; i < nB; i++)
    {
        float pj = vecdot(pointsB[i], axis);
        if(pj < minB) minB = pj;
        if(pj > maxB) maxB = pj;
    }

    return minA <= maxB && minB <= maxA;
}

void getCollisionAxis(const vec* points, int n, vec* axis, int* naxis)
{
    *naxis = n;
    for(int i = 0; i < n; i++)
    {
        vec p1 = points[i];
        vec p2 = points[i + 1 != n ? i+1 : 0];

        axis[i].x = -(p2.y - p1.y);
        axis[i].y = p2.x - p1.x;

        float magn = std::sqrt(axis[i].x * axis[i].x + axis[i].y * axis[i].y);
        axis[i].x /= magn;
        axis[i].y /= magn;
    }
}

bool testCollision(vec* pointsA, int nA, vec* pointsB, int nB, vec* axis, int naxis)
{
    for(int a = 0; a < naxis; a++)
    {
        if(!overlap(pointsA, nA, pointsB, nB, axis[a]))
            return false;
    }

    return true;
}

int main()
{
    vec t = {0.0f, 1.2f};
    vec rec[4] = {{-1.0f, 1.0f}, {1.0f, 1.0f}, {1.0f, -1.0f}, {-1.0f, -1.0f} };

    vec pointsA[4];
    vec pointsB[4];
    
    memcpy(pointsA, rec, 32);
    memcpy(pointsB, rec, 32);
    
    for(int i = 0; i < 4; i++)
    {
        pointsB[i].x += t.x;
        pointsB[i].y += t.y;
    }

    vec* axisA;
    vec* axisB;
    int nAxisA, nAxisB;
    axisA = (vec*)malloc(4 * sizeof(vec));
    axisB = (vec*)malloc(4 * sizeof(vec));
    
    getCollisionAxis(pointsA, 4, axisA, &nAxisA);
    getCollisionAxis(pointsB, 4, axisB, &nAxisB);
    
    vec* axis;
    axis = (vec*)malloc((nAxisA + nAxisB) * sizeof(vec));

    memcpy(axis, axisA, nAxisA * sizeof(vec));
    memcpy(axis + nAxisA, axisB, nAxisB * sizeof(vec));
    
    if(testCollision(pointsA, 4, pointsB, 4, axis, nAxisA+nAxisB))
    {
        std::cout << "nice";
    }else
    {
        std::cout << "something went wrong";
    }

    free(axisA);
    free(axisB);
    free(axis);
    
    return 0;
}