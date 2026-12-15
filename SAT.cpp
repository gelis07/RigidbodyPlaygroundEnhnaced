#include "SAT.hpp"
#include <cmath>


float vecdot(vec v1, vec v2)
{
    return v1.x * v2.x + v1.y*v2.y;
}

bool getMTV(vec* pointsA, int nA, vec* pointsB, int nB, vec* axis, int naxis, vec* mtv, vec* normOut, float* depthOut)
{
    float minOverlap = 1e30f;
    vec smallestAxis = {0.0f, 0.0f};

    for(int a = 0; a < naxis; a++)
    {
        float minA = vecdot(pointsA[0], axis[a]), maxA = minA;
        for(int i = 1; i < nA; i++)
        {
            float pj = vecdot(pointsA[i], axis[a]);
            if(pj < minA) minA = pj;
            if(pj > maxA) maxA = pj;
        }

        float minB = vecdot(pointsB[0], axis[a]), maxB = minB;
        for(int i = 1; i < nB; i++)
        {
            float pj = vecdot(pointsB[i], axis[a]);
            if(pj < minB) minB = pj;
            if(pj > maxB) maxB = pj;
        }

        if(maxA < minB || maxB < minA)
        {
            mtv->x = 0.0f;
            mtv->y = 0.0f;
            if(normOut) *normOut = {0.0f, 0.0f};
            if(depthOut) *depthOut = 0.0f;
            return false;
        }

        float o1 = maxA - minB;
        float o2 = maxB - minA;
        float depth = o1 < o2 ? o1 : o2;

        if(depth < minOverlap)
        {
            minOverlap = depth;
            smallestAxis = axis[a];
        }
    }

    // Ensure `smallestAxis` points from B toward A
    vec centerA = {0.0f, 0.0f};
    for(int i = 0; i < nA; i++)
    {
        centerA.x += pointsA[i].x;
        centerA.y += pointsA[i].y;
    }
    centerA.x /= nA;
    centerA.y /= nA;

    vec centerB = {0.0f, 0.0f};
    for(int i = 0; i < nB; i++)
    {
        centerB.x += pointsB[i].x;
        centerB.y += pointsB[i].y;
    }
    centerB.x /= nB;
    centerB.y /= nB;

    vec dir = {centerA.x - centerB.x, centerA.y - centerB.y};
    if(vecdot(dir, smallestAxis) < 0.0f)
    {
        smallestAxis.x = -smallestAxis.x;
        smallestAxis.y = -smallestAxis.y;
    }

    mtv->x = smallestAxis.x * minOverlap;
    mtv->y = smallestAxis.y * minOverlap;
    if(normOut) *normOut = smallestAxis;
    if(depthOut) *depthOut = minOverlap;
    return true;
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


edge getObjectFeatures(vec* points, int n, vec norm)
{
    float max = -INFINITY;
    int idx = 0;
    for(int i = 0; i < n; i++)
    {
        float proj = vecdot(norm, points[i]);
        if(proj > max)
        {
            max = proj;
            idx = i;
        }
    }


    vec v = points[idx];
    vec v1 = points[idx+1 != n ? idx+1 : 0];
    vec v0 = points[idx > 0 ? idx - 1 : n - 1];

    vec l;
    l.x = v.x - v1.x;
    l.y = v.y - v1.y;

    vec r;
    r.x = v.x - v0.x;
    r.y = v.y - v0.y;

    float lmagn = std::sqrt(l.x*l.x + l.y*l.y);
    float rmagn = std::sqrt(r.x*r.x + r.y*r.y);
    r.x /= rmagn; r.y /= rmagn;
    l.x /= lmagn; l.y /= lmagn;
    if(vecdot(r,norm) <= vecdot(l,norm))
        return {v,v0,v};
    else
        return {v,v,v1};
}

std::vector<vec> clip(vec v1, vec v2, vec n, float o)
{
    std::vector<vec> points;
    float d1 = vecdot(v1,n) - o;
    float d2 = vecdot(v2,n) - o;

    if(d1>=0) points.push_back(v1);
    if(d2>=0) points.push_back(v2);

    if(d1*d2 < 0.0f)
    {
        vec e;
        e.x = v2.x - v1.x;
        e.y = v2.y - v1.y;

        float u = d1 / (d1-d2);
        e.x *= u;
        e.y *= u;

        e.x += v1.x;
        e.y += v1.y;
        points.push_back(e);
    }
    return points;
}

colisionResolution getContactPoints(vec* pointsA, int nA, vec* pointsB, int nB, vec n)
{
    edge e1 = getObjectFeatures(pointsA, nA, {-n.x, -n.y});
    edge e2 = getObjectFeatures(pointsB, nB, n);

    vec e1v = {e1.v2.x - e1.v1.x, e1.v2.y - e1.v1.y};
    vec e2v = {e2.v2.x - e2.v1.x, e2.v2.y - e2.v1.y};

    float len1 = std::sqrt(e1v.x * e1v.x + e1v.y * e1v.y);
    float len2 = std::sqrt(e2v.x * e2v.x + e2v.y * e2v.y);
    if (len1 < 1e-6f || len2 < 1e-6f) return {};

    edge ref, inc;
    vec refv;
    bool flip = false;
    if (std::abs(vecdot(e1v, n)) / len1 <= std::abs(vecdot(e2v, n)) / len2)
    {
        ref = e1;
        inc = e2;
        refv = {e1v.x / len1, e1v.y / len1};
    }
    else
    {
        ref = e2;
        inc = e1;
        refv = {e2v.x / len2, e2v.y / len2};
        flip = true;
    }

    float o1 = vecdot(refv, ref.v1);
    std::vector<vec> contp = clip(inc.v1, inc.v2, refv, o1);
    if (contp.empty()) return {};

    float o2 = vecdot(refv, ref.v2);
    if (contp.size() >= 2)
    {
        contp = clip(contp[0], contp[1], {-refv.x, -refv.y}, -o2);
        if (contp.empty()) return {};
    }
    else if (vecdot(contp[0], {-refv.x, -refv.y}) + o2 < 0.0f)
    {
        return {};
    }

    vec refNorm = {refv.y, -refv.x};
    vec outwardDir = flip ? n : vec{-n.x, -n.y};
    if (vecdot(refNorm, outwardDir) < 0.0f)
        refNorm = {-refNorm.x, -refNorm.y};

    float max = vecdot(refNorm, ref.max);
    std::vector<float> depth;

    for (int i = static_cast<int>(contp.size()) - 1; i >= 0; --i)
    {
        float separation = vecdot(refNorm, contp[i]) - max;
        if (separation > 1e-4f)
        {
            contp.erase(contp.begin() + i);
        }
    }

    for (const vec& p : contp)
        depth.push_back(std::max(0.0f, max - vecdot(refNorm, p)));

    return {contp, depth};
}