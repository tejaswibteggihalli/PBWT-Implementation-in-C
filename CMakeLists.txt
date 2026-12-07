cmake_minimum_required(VERSION 3.15)
project(PBWT_Developer_1 LANGUAGES C)

# Enforce strict C11 standard
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

# Compiler warning flags across MSVC and GCC/Clang
if(MSVC)
    add_compile_options(/W4 /permissive-)
else()
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()

# Core PBWT static library
add_library(pbwt STATIC
    src/pbwt.c
    src/query.c
)

target_include_directories(pbwt
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
)

# Demo executable
add_executable(pbwt_demo
    demo/demo.c
)
target_link_libraries(pbwt_demo PRIVATE pbwt)
target_include_directories(pbwt_demo PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

# Verification Test Suite & CTest registration
enable_testing()

add_executable(pbwt_test
    tests/test_pbwt.c
)
target_link_libraries(pbwt_test PRIVATE pbwt)
target_include_directories(pbwt_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)

add_test(NAME pbwt_test COMMAND pbwt_test)
