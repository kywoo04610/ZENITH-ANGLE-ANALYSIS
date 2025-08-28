cmake_minimum_required(VERSION 3.10)
project(Zenith_angle)

set(CMAKE_CXX_STANDARD 17)

find_package(ROOT REQUIRED COMPONENTS RIO Hist Graf)

add_executable(muon_flux_analysis
    src/main.cpp
    src/MuonAnalyzer.cpp
)

target_include_directories(muon_flux_analysis PRIVATE ${ROOT_INCLUDE_DIRS})
target_link_libraries(muon_flux_analysis PRIVATE ${ROOT_LIBRARIES})
