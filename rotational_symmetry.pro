TEMPLATE = app
CONFIG += app_bundle c++11
CONFIG -= qt

TARGET = patch_decomposer

TRACEFIELD_DIR = "../TracingFieldLib/include"
IMGUI_DIR  = "/Users/134750/Desktop/imgui/"
GLEWPATH   = "/Users/134750/Desktop/code/lib/glew"
IGLLIB    = ../TracingFieldLib/external_lib/libigl/include/
EIGENPATH  = "../TracingFieldLib/external_lib/eigen-3.4.0/"
DIRECTIONALPATH = "../TracingFieldLib/external_lib/Directional/include/"

INCLUDEPATH += $$IMGUI_DIR
INCLUDEPATH += $$TRACEFIELD_DIR
INCLUDEPATH += $$IMGUI_DIR/backends
INCLUDEPATH += /opt/homebrew/include
INCLUDEPATH += $$GLEWPATH/include
INCLUDEPATH += $$GEOLIB_DIR
INCLUDEPATH += $$EIGENPATH
INCLUDEPATH += $$IGLLIB
INCLUDEPATH += $$DIRECTIONALPATH
INCLUDEPATH += $$CLIPPERPATH

SOURCES = main.cpp
SOURCES += $$IMGUI_DIR/imgui.cpp $$IMGUI_DIR/imgui_demo.cpp $$IMGUI_DIR/imgui_draw.cpp $$IMGUI_DIR/imgui_tables.cpp $$IMGUI_DIR/imgui_widgets.cpp
SOURCES += $$IMGUI_DIR/backends/imgui_impl_glfw.cpp $$IMGUI_DIR/backends/imgui_impl_opengl2.cpp
SOURCES += $$GLEWPATH/src/glew.c
HEADERS += $$TRACEFIELD_DIR/solve/least_squares_lin_constraint_solver.h


HEADERS += CMakeLists.txt

LIBS += -framework OpenGL -framework Cocoa -framework IOKit -framework CoreVideo
LIBS += -L/opt/homebrew/lib -lglfw
