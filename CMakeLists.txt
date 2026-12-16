cmake_minimum_required(VERSION 3.16)
project(rb)

set(CMAKE_CXX_STANDARD 23)

find_package(raylib REQUIRED)

add_executable(rb
    main.cpp
    collisions.cpp
    solver.cpp
    SAT.cpp
    rlimgui/rlImGui.cpp
    rlimgui/imgui/imgui_widgets.cpp
    rlimgui/imgui/imgui_draw.cpp
    rlimgui/imgui/imgui_internal.h
    rlimgui/imgui/imgui_tables.cpp
    rlimgui/imgui/imgui.cpp
    rlimgui/imgui/imgui_demo.cpp
)

target_compile_options(rb PRIVATE
    # -Ofast
    -march=native
    # -funroll-loops
    # -finline-functions
)
target_link_libraries(rb PRIVATE raylib)
