CMAKE_MINIMUM_REQUIRED (VERSION 3.26)
PROJECT(CavityTFIMPhotonCounting CXX)
SET(CMAKE_CXX_STANDARD 20)

# force Release if not otherwise specified
IF(NOT CMAKE_BUILD_TYPE)
  SET(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
ENDIF()

# enable interprocedural optimization
SET(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)

# add compiler-specific flags
IF (MSVC)
    SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -D_CRT_NONSTDC_NO_DEPRECATE -D_CRT_SECURE_NO_WARNINGS -D_SILENCE_ALL_CXX17_DEPRECATION_WARNINGS")
ENDIF()
IF(MSVC)
    # /arch:AVX2 enables both AVX2 and FMA3 on MSVC.
    MESSAGE(STATUS "x86-64 target: enabling /arch:AVX2 (AVX2 + FMA3)")
    ADD_COMPILE_OPTIONS(/arch:AVX2)
ELSE()
    IF(APPLE)
        # On macOS the effective target arch comes from CMAKE_OSX_ARCHITECTURES
        # (set by cibuildwheel via CIBW_ARCHS_MACOS). We only ship arm64 wheels now,
        # but keep the guard so an explicit x86_64 build still gets the right flags.
        IF(CMAKE_OSX_ARCHITECTURES)
            IF("x86_64" IN_LIST CMAKE_OSX_ARCHITECTURES)
                MESSAGE(STATUS "x86-64 target: enabling -mavx2 -mfma (AVX2 + FMA3)")
                ADD_COMPILE_OPTIONS(-mavx2 -mfma)
            ENDIF()
        ENDIF()
    ELSE()
        MESSAGE(STATUS "x86-64 target: enabling -mavx2 -mfma (AVX2 + FMA3)")
        ADD_COMPILE_OPTIONS(-mavx2 -mfma)
    ENDIF()
ENDIF()


# Python: Stable ABI (abi3) modules require the SABIModule component (Python >= 3.12).
FIND_PACKAGE(Python 3.12 REQUIRED COMPONENTS Interpreter Development.Module Development.SABIModule)
# Add nanobind submodule
ADD_SUBDIRECTORY(submodules/nanobind)
# Eigen C++ (header-only)
INCLUDE_DIRECTORIES(submodules/eigen)


# option to use Intel MKL libraries (for mobius & Windows)
OPTION(USE_MKL "Enable Intel MKL libraries" OFF)
IF (USE_MKL)
    SET(BLA_VENDOR Intel10_64lp)

    IF(EXISTS ${MKL_DIRECTORY})
        MESSAGE(STATUS "Setting MKLROOT to ${MKL_DIRECTORY}")
        SET(ENV{MKLROOT} "${MKL_DIRECTORY}")
    ENDIF()

    # find BLAS and LAPACK
    FIND_PACKAGE(BLAS REQUIRED)
    FIND_PACKAGE(LAPACK REQUIRED)

    # tell Eigen to use MKL
    TARGET_COMPILE_DEFINITIONS(CavityTFIMPhotonCounting PRIVATE EIGEN_USE_MKL_ALL)
ENDIF()

# create library
NANOBIND_ADD_MODULE(CavityTFIMPhotonCounting
    STABLE_ABI
    NB_STATIC
    NOMINSIZE   # keep the project's -O3 (max optimizations)

    py.cpp
    version.cpp
    options.cpp
    TFIMModel.cpp
)

IF (USE_MKL)
    TARGET_LINK_LIBRARIES(CavityTFIMPhotonCounting PRIVATE ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
ENDIF()