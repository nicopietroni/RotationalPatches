#cmake_minimum_required(VERSION 3.1)
cmake_minimum_required(VERSION 3.16)
project(rot_symm_deco)

# Set the C++ standard to C++17
set(CMAKE_CXX_STANDARD 17)

# Release by default: the fit of the rotational patches is much slower in Debug
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type" FORCE)
endif()

list(PREPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

# as the other applications of TracingFieldLib: the LUT of the patch
# quadrangulation (relative to the build folder)
set(LUT_PATH "../../TracingFieldLib/include/Lut.txt")
add_compile_definitions(LUT_PATH="${LUT_PATH}")

set(IMGUI_DIR "/Users/134750/Desktop/imgui/" CACHE INTERNAL "")
# set(GLEWPATH "/Users/134750/Desktop/code/lib/glew" CACHE INTERNAL "")
# (GLEW installed, as the other applications: brew install glew)
set(TRACEFIELD_DIR = "../TracingFieldLib/include" CACHE INTERNAL "")
set(EIGENPATH  = "../TracingFieldLib/external_lib/eigen-3.4.0/" CACHE INTERNAL "")
# set(DIRECTIONALPATH  = "../TracingFieldLib/external_lib/Directional/include/" CACHE INTERNAL "")
# (not used by the new library)
set(IGLLIB  = "../TracingFieldLib/external_lib/libigl/include/" CACHE INTERNAL "")

include_directories(${TRACEFIELD_DIR})
include_directories(${IMGUI_DIR})
include_directories(${IMGUI_DIR}/backends)
include_directories(/opt/homebrew/include)
# include_directories(${GLEWPATH}/include)
include_directories(${EIGENPATH})
# include_directories(${DIRECTIONALPATH})
include_directories(${IGLLIB})

#include the spline fitting of the rotational patches
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/rotational_patch_include/core)

#include alglib (for optimization) and FADBAD++ (for autoDiff)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/rotational_patch_include/libs/alglib-4.01.0.cpp.gpl/alglib-cpp/src/)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/rotational_patch_include/libs/FADBAD++-2.1/FADBAD++/)

file(GLOB ALGLIB_SRC "${CMAKE_CURRENT_SOURCE_DIR}/rotational_patch_include/libs/alglib-4.01.0.cpp.gpl/alglib-cpp/src/*.cpp")

find_library(GLEW_LIB NAMES GLEW glew PATHS /opt/homebrew/lib /usr/local/lib)
find_path(GLEW_INCLUDE_DIR GL/glew.h PATHS /opt/homebrew/include /usr/local/include)
if(NOT GLEW_LIB OR NOT GLEW_INCLUDE_DIR)
  message(FATAL_ERROR "GLEW not found")
endif()

add_executable(${PROJECT_NAME} main.cpp
               ${IMGUI_DIR}/imgui.cpp
               ${IMGUI_DIR}/imgui_demo.cpp
               ${IMGUI_DIR}/imgui_draw.cpp
               ${IMGUI_DIR}/imgui_tables.cpp
               ${IMGUI_DIR}/imgui_widgets.cpp
               ${IMGUI_DIR}/backends/imgui_impl_glfw.cpp
               # ${GLEWPATH}/src/glew.c
               ${IMGUI_DIR}/backends/imgui_impl_opengl2.cpp
               ${ALGLIB_SRC}
               )

target_include_directories(${PROJECT_NAME} PRIVATE ${GLEW_INCLUDE_DIR})

# the decomposition uses threads
find_package(Threads REQUIRED)
target_compile_options(${PROJECT_NAME} PRIVATE
  $<$<CONFIG:Release>:-O3 -DNDEBUG>)

target_link_libraries(${PROJECT_NAME}
    ${GLEW_LIB}
    Threads::Threads
    "-framework OpenGL"
    "-framework Cocoa"
    "-framework IOKit"
    "-framework CoreVideo"
    "-L/opt/homebrew/lib"
    "-lglfw"
)
