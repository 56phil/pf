cmake_minimum_required(VERSION 3.20)
project(pf LANGUAGES CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(PkgConfig REQUIRED)
pkg_check_modules(CLN REQUIRED cln)

add_executable(pf src/main.cpp)
target_include_directories(pf PRIVATE ${CLN_INCLUDE_DIRS})
target_link_directories(pf PRIVATE ${CLN_LIBRARY_DIRS})
target_link_libraries(pf PRIVATE ${CLN_LIBRARIES})
target_compile_options(pf PRIVATE -Wall -Wextra -O2)
