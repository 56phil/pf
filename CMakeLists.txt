cmake_minimum_required(VERSION 3.20)
project(pf LANGUAGES CXX)

enable_testing()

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

add_executable(test_ecm tests/test_ecm.cpp)
target_include_directories(test_ecm PRIVATE src ${CLN_INCLUDE_DIRS})
target_link_directories(test_ecm PRIVATE ${CLN_LIBRARY_DIRS})
target_link_libraries(test_ecm PRIVATE ${CLN_LIBRARIES})
target_compile_options(test_ecm PRIVATE -Wall -Wextra -O2)

add_test(NAME ecm_unit COMMAND test_ecm)
add_test(NAME cli COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli.sh
                            $<TARGET_FILE:pf>)
