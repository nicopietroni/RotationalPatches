cmake_minimum_required(VERSION 3.1)
project(rot_symm_deco)

# Set the C++ standard to C++17
set(CMAKE_CXX_STANDARD 17)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type" FORCE)
endif()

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
#include_directories(${CLIPPERPATH})

add_executable(${PROJECT_NAME} main.cpp
               ${IMGUI_DIR}/imgui.cpp
               ${IMGUI_DIR}/imgui_demo.cpp
               ${IMGUI_DIR}/imgui_draw.cpp
               ${IMGUI_DIR}/imgui_tables.cpp
               ${IMGUI_DIR}/imgui_widgets.cpp
               ${IMGUI_DIR}/backends/imgui_impl_glfw.cpp
               ${IMGUI_DIR}/backends/imgui_impl_opengl2.cpp
               ${GLEWPATH}/src/glew.c)

target_link_libraries(${PROJECT_NAME}
    "-framework OpenGL"
    "-framework Cocoa"
    "-framework IOKit"
    "-framework CoreVideo"
    "-L/opt/homebrew/lib"
    "-lglfw"
)
