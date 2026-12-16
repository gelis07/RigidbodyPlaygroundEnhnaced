#include <chrono>
#include <cmath>
#include <cstdlib>
#include <raylib.h>
#include <vector>
#include "vecMath.hpp"
#define NO_FONT_AWESOME
#include "rlimgui/rlImGui.h"
#include "collisions.hpp"
#include "solver.hpp"
#include "rlimgui/imgui/imgui.h"
#include "debugInfo.hpp"

constexpr float e = 0.0f;
constexpr float density = 1.0f;
constexpr float pi = 3.1415926535f;

float normRandom()
{
    return (float)rand() / RAND_MAX;
}

Color randColor()
{
    return (Color){
        static_cast<unsigned char>(normRandom() * 255),
        static_cast<unsigned char>(normRandom() * 255),
        static_cast<unsigned char>(normRandom() * 255),
        255
    };
}

void initScene(Rectangles& cs, int n)
{
    cs.color.resize(n);
    cs.s.resize(n);
    cs.u.resize(n);
    cs.invMass.resize(n);
    cs.invInertia.resize(n);
    cs.p.resize(n);
    cs.q.resize(n);

    cs.color[n - 1] = randColor();
    cs.u[n - 1] = {0.0f, 0.0f, 0.0f};
    cs.invMass[n - 1] = 0.0f;
    cs.invInertia[n - 1] = 0.0f;
}

void setupImGui(float scale)
{
    rlImGuiSetup(true);

    ImGuiIO& io = ImGui::GetIO();
    ImGuiStyle& style = ImGui::GetStyle();
    style.ScaleAllSizes(scale);

    const char* fontPath = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf";
    if (FileExists(fontPath))
    {
        io.Fonts->Clear();
        io.Fonts->AddFontFromFileTTF(fontPath, 16.0f * scale);
    }
    else
    {
        io.FontGlobalScale = scale;
    }
}

void updateGround(Rectangles& cs, int width, int height)
{
    cs.s[0].x = static_cast<float>(width);
    cs.s[0].y = 50.0f;
    cs.p[0] = {static_cast<float>(width >> 2), static_cast<float>(height)};
}

void spawnRectangleAtMouse(Rectangles& cs, std::vector<vec>& points, int& n)
{
    n++;
    points.resize(4 * n);
    cs.color.push_back(randColor());
    cs.u.push_back({0.0f, 0.0f, 0.0f});

    vec s = {10.0f, 10.0f};
    cs.s.push_back(s);

    int recWidth = static_cast<int>(s.x);
    int recHeight = static_cast<int>(s.y);
    float invMass = std::pow(10.0f, 4) / (density * recWidth * recHeight);
    float invInertia = 12.0f * invMass / (4.0f * (recWidth * recWidth + recHeight * recHeight));
    cs.invInertia.push_back(invInertia);
    cs.invMass.push_back(invMass);

    Vector2 mousePos = GetMousePosition();
    cs.p.push_back({mousePos.x, mousePos.y});
    cs.q.push_back(0.0f);
}

void stepPhysics(Rectangles& cs, std::vector<vec>& points, int n, int compN, float dt)
{
    auto frameStart = std::chrono::steady_clock::now();
    cdebug.clear();
    ss.str("");

    applyGravity(cs, n, dt);
    computeAllVertices(cs, n, points.data());
    collisionDetectionData colDetection = collisionDetection(points.data(), n, compN, cs);
    CollisionResolution(colDetection, cs, n, compN, e);
    updatePositions(cs, n, dt);

    auto frameEnd = std::chrono::steady_clock::now();
    // ss << "Frame dt: " << std::chrono::duration<float, std::milli>(frameEnd - frameStart).count() << '\n';
    ss << n;
}

void drawRectangles(const Rectangles& cs, int n)
{
    for (int i = 0; i < n; i++)
    {
        DrawRectanglePro(
            {cs.p[i].x, cs.p[i].y, cs.s[i].x * 2.0f, cs.s[i].y * 2.0f},
            {cs.s[i].x, cs.s[i].y},
            -cs.q[i] * (180.0f / pi),
            cs.color[i]
        );
    }
}

void drawDebugOverlay()
{
    ImGui::Text("%s", ss.str().c_str());
    for (size_t i = 0; i < cdebug.size(); i++)
        DrawCircle(cdebug[i].x, cdebug[i].y, cdebug[i].r, RED);
}

void renderFrame(const Rectangles& cs, int n)
{
    ClearBackground(RAYWHITE);
    rlImGuiBegin();
    ImGui::Begin("test");

    drawDebugOverlay();
    drawRectangles(cs, n);

    ImGui::End();
    rlImGuiEnd();
}

int main()
{
    const int screenWidth = 1920;
    const int screenHeight = 1080;
    int n = 1;
    int compN = 3;
    constexpr float dt = fixedDt;
    SetConfigFlags(FLAG_WINDOW_RESIZABLE | FLAG_WINDOW_MAXIMIZED | FLAG_WINDOW_HIGHDPI);
    InitWindow(screenWidth, screenHeight, "rb");
    SetTargetFPS(60);
    bool playSimulation = false;

    Rectangles cs;
    initScene(cs, n);

    std::vector<vec> points(4 * n);
    setupImGui(1.0f);

    while (!WindowShouldClose())
    {
        updateGround(cs, GetScreenWidth(), GetScreenHeight());
        if (IsMouseButtonDown(MOUSE_BUTTON_LEFT))
            spawnRectangleAtMouse(cs, points, n);

        BeginDrawing();
        if (IsKeyPressed(KEY_SPACE))
            playSimulation = !playSimulation;
        if (IsKeyPressed(KEY_RIGHT) || IsKeyDown(KEY_P) || playSimulation)
            stepPhysics(cs, points, n, compN, dt);

        renderFrame(cs, n);
        EndDrawing();
    }

    rlImGuiShutdown();
    CloseWindow();
    return 0;
}
