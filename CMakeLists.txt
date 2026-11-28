cmake_minimum_required(VERSION 3.28)
project(cell_mix_test)

set(CMAKE_CXX_STANDARD 20)

add_executable(cell_mix_test main.cpp
        test_lagrange.cpp
        lagrange.h
        lagrange.cpp
        eos.h
        eos.cpp
        test_eos.cpp
        test_framework.h
        riemann.h
        riemann.cpp
        test_riemann.cpp
        mixed_cell.h
        mixed_cell.cpp
        test_mixed_cell.cpp)
