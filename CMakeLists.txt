cmake_minimum_required(VERSION 3.20)

project(SparseBinaryMatrixBenchmark
    VERSION 1.0
    LANGUAGES CXX
)

# Use a modern C++ standard.
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

file(GLOB SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
)

add_executable(matrix_benchmark ${SOURCES})

# Allow source files to include headers from src/.
target_include_directories(matrix_benchmark
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
)

find_package(OpenMP REQUIRED)

target_link_libraries(matrix_benchmark PRIVATE OpenMP::OpenMP_CXX)

# Compiler warnings.
if(MSVC)
    target_compile_options(matrix_benchmark PRIVATE
        /W4
    )
else()
    target_compile_options(matrix_benchmark PRIVATE
        -Wall
        -Wextra
        -Wpedantic
    )
endif()
