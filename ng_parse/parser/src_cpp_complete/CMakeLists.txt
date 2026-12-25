# ngparse in C++17: static library with the C interface of ../../include/ngparse.h,
# command line tool, unit tests (`ctest`).
cmake_minimum_required(VERSION 3.15)
project(ngparse VERSION 0.1.0 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
# ngspice is linked with the static runtime (/MT)
set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
if(MSVC)
    add_compile_definitions(_CRT_SECURE_NO_WARNINGS)
    add_compile_options(/W4 /utf-8 /permissive-)
else()
    add_compile_options(-Wall -Wextra)
endif()

find_package(Threads REQUIRED)

add_library(ngparse STATIC
    src/cards.cpp
    src/expr.cpp
    src/ngparse_ffi.cpp
    src/params.cpp
    src/preprocess.cpp
    src/reader.cpp
    src/subckt.cpp
    src/table.cpp
    src/util.cpp)
target_include_directories(ngparse PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/../../include
                                          ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(ngparse PUBLIC Threads::Threads)
set_target_properties(ngparse PROPERTIES POSITION_INDEPENDENT_CODE ON)

add_executable(ngparse_cli src/main.cpp)
set_target_properties(ngparse_cli PROPERTIES OUTPUT_NAME ngparse)
target_link_libraries(ngparse_cli PRIVATE ngparse)

enable_testing()
add_executable(ngparse_tests src/tests.cpp)
target_link_libraries(ngparse_tests PRIVATE ngparse)
add_test(NAME ngparse_tests COMMAND ngparse_tests)
