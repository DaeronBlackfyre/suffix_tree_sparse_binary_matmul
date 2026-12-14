cmake_minimum_required(VERSION 3.20)

include(FetchContent)

project(SparseBinaryMatrixBenchmark
    VERSION 1.0
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(LIBSAIS_USE_OPENMP ON CACHE BOOL "" FORCE)
set(LIBSAIS_BUILD_SHARED_LIB OFF CACHE BOOL "" FORCE)

FetchContent_Declare(
    libsais
    GIT_REPOSITORY https://github.com/IlyaGrebnov/libsais.git
    GIT_TAG v2.12.2
)

FetchContent_MakeAvailable(libsais)

file(GLOB SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
)

add_executable(matrix_benchmark ${SOURCES})

target_include_directories(matrix_benchmark
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
        $ENV{HOME}/include
)

target_link_directories(matrix_benchmark
    PRIVATE
        $ENV{HOME}/lib
)

find_package(OpenMP REQUIRED)

target_link_libraries(matrix_benchmark 
    PRIVATE 
        libsais 
        OpenMP::OpenMP_CXX
        sdsl
        divsufsort
        divsufsort64)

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
        -O3
    )
endif()
