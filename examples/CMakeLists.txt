cmake_minimum_required(VERSION 3.20)
project(KrisiteExamples LANGUAGES CXX)

if(NOT TARGET Krisite::krisite)
    find_package(Krisite REQUIRED)
endif()

add_executable(krisite_example_basic_boolean basic_boolean.cpp)
target_link_libraries(krisite_example_basic_boolean PRIVATE Krisite::krisite)
target_compile_features(krisite_example_basic_boolean PRIVATE cxx_std_20)
