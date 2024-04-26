#cmake_minimum_required(VERSION 3.1)
cmake_minimum_required(VERSION 3.16)
project(rot_symm_deco)

# Set the C++ standard to C++17
set(CMAKE_CXX_STANDARD 17)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type" FORCE)
endif()

list(PREPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

#set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Ofast")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Ofast")
#set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -march=native")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
#set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -finline-functions -finline-limit=1000")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -finline-functions -finline-limit=1000")
#set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -flto")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -flto")
#set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fprofile-generate")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fprofile-generate")


set(IMGUI_DIR "/Users/134750/Desktop/imgui/" CACHE INTERNAL "")
set(GLEWPATH "/Users/134750/Desktop/code/lib/glew" CACHE INTERNAL "")
set(TRACEFIELD_DIR = "../TracingFieldLib/include" CACHE INTERNAL "")
set(EIGENPATH  = "../TracingFieldLib/external_lib/eigen-3.4.0/" CACHE INTERNAL "")
set(DIRECTIONALPATH  = "../TracingFieldLib/external_lib/Directional/include/" CACHE INTERNAL "")
set(IGLLIB  = "../TracingFieldLib/external_lib/libigl/include/" CACHE INTERNAL "")
#set(ANNLIB  = "./libs/ann_1.1.2/include/" CACHE INTERNAL "")
#set(CLIPPERPATH  = "./external/Clipper/" CACHE INTERNAL "")
#set(GUROBI_OPT ON)

include_directories(${TRACEFIELD_DIR})
include_directories(${IMGUI_DIR})
include_directories(${IMGUI_DIR}/backends)
include_directories(/opt/homebrew/include)
include_directories(${GLEWPATH}/include)
include_directories(${EIGENPATH})
include_directories(${DIRECTIONALPATH})
include_directories(${IGLLIB})
include_directories(${BROWS_DIR})
#include alglib (for optimization) and FADBAD++ (for autoDiff)

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/rotational_patch_include/core)

#include alglib (for optimization) and FADBAD++ (for autoDiff)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/rotational_patch_include/libs/alglib-4.01.0.cpp.gpl/alglib-cpp/src/)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/rotational_patch_include/libs/FADBAD++-2.1/FADBAD++/)

#include_directories(${CLIPPERPATH})

file(GLOB ALGLIB_SRC "${CMAKE_CURRENT_SOURCE_DIR}/rotational_patch_include/libs/alglib-4.01.0.cpp.gpl/alglib-cpp/src/*.cpp")

add_executable(
             #${PROJECT_NAME}/rotational_patch_include/cubic_b_spline.cpp
             #${PROJECT_NAME}/spline_curve_fitting.cpp
              ${PROJECT_NAME} main.cpp
               ${IMGUI_DIR}/imgui.cpp
               ${IMGUI_DIR}/imgui_demo.cpp
               ${IMGUI_DIR}/imgui_draw.cpp
               ${IMGUI_DIR}/imgui_tables.cpp
               ${IMGUI_DIR}/imgui_widgets.cpp
               ${IMGUI_DIR}/backends/imgui_impl_glfw.cpp
               ${GLEWPATH}/src/glew.c
               ${IMGUI_DIR}/backends/imgui_impl_opengl2.cpp
               ${ALGLIB_SRC}
               #./rotational_patch_include/cubic_b_spline.cpp
               #./rotational_patch_include/spline_curve_fitting.cpp
               )
#add_executable(${PROJECT_NAME} main.cpp ${ALGLIB_SRC})
               
target_link_libraries(${PROJECT_NAME}
    "-framework OpenGL"
    "-framework Cocoa"
    "-framework IOKit"
    "-framework CoreVideo"
    "-L/opt/homebrew/lib"
    "-lglfw"
)
