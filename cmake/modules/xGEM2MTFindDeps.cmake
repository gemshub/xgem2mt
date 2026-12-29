# Find pybind11 library (if needed)
if(XGEM2MT_BUILD_PYTHON)
    find_package (Python3 COMPONENTS Interpreter Development)
    find_package(pybind11 REQUIRED)
    if(NOT pybind11_FOUND)
        message(WARNING "Could not find pybind11 - the Python module `xGEM2MT` will not be built.")
        set(XGEM2MT_BUILD_PYTHON OFF)
    else()
        message(STATUS "Found pybind11 v${pybind11_VERSION}: ${pybind11_INCLUDE_DIRS}")
    endif()
endif()

# Find the Eigen library (version 3.4 or 5). GEMS3K must use the same Eigen.
find_package(Eigen3 CONFIG REQUIRED)
get_target_property(XGEM2MT_EIGEN_INCLUDE_DIRS Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
message(STATUS "Found Eigen3 v${Eigen3_VERSION}: ${XGEM2MT_EIGEN_INCLUDE_DIRS}")

find_package(GEMS3K REQUIRED)
if(NOT GEMS3K_FOUND)
   message(FATAL_ERROR "GEMS3K library not found")
else()
   message(STATUS "Found GEMS3K v${GEMS3K_VERSION}")
endif()

