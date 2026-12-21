cmake_minimum_required(VERSION 3.18)
project(mcpp LANGUAGES CXX)

# Prefer BoostConfig.cmake with newer CMake/Boost versions.
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# 1. Compilation Modes
message(STATUS "--------------------------------------------------------")
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "Setting build type to 'Release' as none was specified")
  set(CMAKE_BUILD_TYPE
      Release
      CACHE STRING "Choose the type of build" FORCE)
  # Set the possible values of build type for cmake-gui
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release")
elseif(CMAKE_BUILD_TYPE STREQUAL "Release")
  message(STATUS "Setting build type to 'Release'")
else()
  message(STATUS "Setting build type to 'Debug'")
endif()
message(STATUS "--------------------------------------------------------")

# Set specific flags if needed, although standard CMake flags are usually
# sufficient. Debug: -g is standard. -O0 is often default for Debug but we can
# ensure it. Release: -O2 is standard. User asked for high optimization. Match
# the classical Make setup: Debug uses -O0 -g; Release uses -O2 without defining
# NDEBUG. CMake's default Release flags often include -O3 -DNDEBUG, so set the
# cache entries explicitly.
set(CMAKE_CXX_FLAGS_DEBUG
    "-O0 -g"
    CACHE STRING "Debug flags" FORCE)
set(CMAKE_CXX_FLAGS_RELEASE
    "-O2"
    CACHE STRING "Release flags" FORCE)

# Options
option(ENABLE_EXAMPLES "Build examples" OFF)
option(ENABLE_TORCH "Enable Torch interface" OFF)
option(MC__USE_FADBAD "Use the FADBAD++ forward-AD implementation" OFF)

set(MC_INTERVAL_LIBRARY
    "BOOST"
    CACHE STRING
          "Interval library backend: BOOST, PROFIL, FILIB, or NONVERIFIED")
set_property(CACHE MC_INTERVAL_LIBRARY PROPERTY STRINGS BOOST PROFIL FILIB
                                                NONVERIFIED)

# Dependencies

# Python 3 Configuration CUSTOM_PYTHON_PATH may be either: * an executable, e.g.
# /path/to/.venv/bin/python * a virtual-environment/root directory, e.g.
# /path/to/.venv Leave empty to let CMake find Python.
# Of type PATH: CMake then turns a relative path given on the command line into
# an absolute one, taken from the directory cmake was run in. Left relative, it
# would be read from the BUILD directory when the build regenerates its files
# after a change of CMakeLists.txt, and no longer be found. A value that an
# earlier configuration left relative in the cache is resolved here, against the
# source directory, then the build directory, and stored absolute.
set(CUSTOM_PYTHON_PATH
    ""
    CACHE PATH "Custom Python root directory or Python executable")
if(CUSTOM_PYTHON_PATH AND NOT IS_ABSOLUTE "${CUSTOM_PYTHON_PATH}")
  foreach(_base "${CMAKE_SOURCE_DIR}" "${CMAKE_BINARY_DIR}")
    get_filename_component(_abs "${CUSTOM_PYTHON_PATH}" ABSOLUTE BASE_DIR
                           "${_base}")
    if(EXISTS "${_abs}")
      message(
        STATUS "CUSTOM_PYTHON_PATH='${CUSTOM_PYTHON_PATH}' taken as ${_abs}")
      set(CUSTOM_PYTHON_PATH
          "${_abs}"
          CACHE PATH "Custom Python root directory or Python executable" FORCE)
      break()
    endif()
  endforeach()
endif()

if(CUSTOM_PYTHON_PATH)
  if(EXISTS "${CUSTOM_PYTHON_PATH}" AND NOT IS_DIRECTORY
                                        "${CUSTOM_PYTHON_PATH}")
    set(Python3_EXECUTABLE
        "${CUSTOM_PYTHON_PATH}"
        CACHE FILEPATH "Python executable" FORCE)
    message(
      STATUS
        "Custom Python path recognized as executable: ${Python3_EXECUTABLE}")
  elseif(IS_DIRECTORY "${CUSTOM_PYTHON_PATH}")
    set(Python3_ROOT_DIR
        "${CUSTOM_PYTHON_PATH}"
        CACHE PATH "Python root directory" FORCE)
    find_program(
      Python3_EXECUTABLE_HINT
      NAMES python3 python
      PATHS "${CUSTOM_PYTHON_PATH}/bin" "${CUSTOM_PYTHON_PATH}"
      NO_DEFAULT_PATH NO_CMAKE_ENVIRONMENT_PATH NO_SYSTEM_ENVIRONMENT_PATH)
    if(Python3_EXECUTABLE_HINT)
      set(Python3_EXECUTABLE
          "${Python3_EXECUTABLE_HINT}"
          CACHE FILEPATH "Python executable" FORCE)
      message(
        STATUS "Found Python executable in custom root: ${Python3_EXECUTABLE}")
    else()
      message(
        FATAL_ERROR
          "CUSTOM_PYTHON_PATH='${CUSTOM_PYTHON_PATH}' is a directory, but no python/python3 executable was found in it"
      )
    endif()
  else()
    message(
      FATAL_ERROR "CUSTOM_PYTHON_PATH='${CUSTOM_PYTHON_PATH}' does not exist")
  endif()
endif()

# Find Python with the selected executable locked in. Development.Module is the
# appropriate component for building extension modules such as pymcpp; it avoids
# unnecessarily requesting the embedding library.
set(Python3_FIND_VIRTUALENV FIRST)
find_package(
  Python3
  COMPONENTS Interpreter Development.Module
  REQUIRED)

execute_process(
  COMMAND "${Python3_EXECUTABLE}" -c
          "import sysconfig; print(sysconfig.get_path('platlib') or '')"
  OUTPUT_VARIABLE Python3_SITEARCH
  OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)

message(STATUS "--------------------------------------------------------")
message(STATUS "Python3 Interpreter: ${Python3_EXECUTABLE}")
message(STATUS "Python3 Module libs: ${Python3_LIBRARIES}")
message(STATUS "Python3 Includes:    ${Python3_INCLUDE_DIRS}")
message(STATUS "Python3 site-packages: ${Python3_SITEARCH}")
message(STATUS "--------------------------------------------------------")

# pybind11: prefer the vendored submodule; fall back to an installed pybind11
# package (e.g. from pip, as in sdist builds where the submodule is absent).
set(PYBIND11_FINDPYTHON ON)
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/extern/pybind11/CMakeLists.txt")
  add_subdirectory(extern/pybind11)
  set(PYMCPP_VENDORED_PYBIND11 ON)
else()
  find_package(pybind11 CONFIG REQUIRED)
  set(PYMCPP_VENDORED_PYBIND11 OFF)
  # The wheels of pymcpp, cronos-mcpp and canon-mcpp are built with pybind11 3.0.4 (pyproject.toml): modules exchange
  # objects only when built with the same pybind11 internals, which 3.1 changed.
  if(pybind11_VERSION VERSION_LESS 3.0 OR pybind11_VERSION VERSION_GREATER_EQUAL 3.1)
    message(WARNING "pybind11 ${pybind11_VERSION} found (${pybind11_DIR}): the pymcpp wheels, and the cronos-mcpp and "
                    "canon-mcpp wheels built on them, use pybind11 3.0.4, and this module will not exchange objects with "
                    "them. Install pybind11==3.0.4, or check out the submodule extern/pybind11.")
  endif()
endif()

# Boost Always find Boost because it might be used for other things or by
# default
find_package(Boost CONFIG REQUIRED)

# Armadillo
find_package(Armadillo REQUIRED)
# Armadillo is used HEADER-ONLY (2026-10-07): ARMA_DONT_USE_WRAPPER, with BLAS and LAPACK linked directly (as the
# Windows wheels already did).  Its runtime wrapper library, libarmadillo, also links whatever Armadillo was built
# with -- e.g. Homebrew's ARPACK, itself built with MPI, which put a whole OpenMPI stack into the macOS wheels -- though
# MC++ uses only its dense linear algebra (no ARPACK, no SuperLU).  MC_ARMA_WRAPPER=ON restores the wrapper.
option(MC_ARMA_WRAPPER "Link Armadillo's runtime wrapper library instead of BLAS/LAPACK directly" OFF)

# LAPACK / BLAS
find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)

# Torch (Optional)
#
# Important: do not call find_package(Torch) here.  PyTorch's TorchConfig.cmake
# can enable CUDA and force CMake to identify nvcc even when MC++ only needs
# CPU-side libtorch symbols.  For MC++ we only link against torch_cpu and c10.
#
# TORCH_PYTHON_PREFIX may be: * the torch Python package directory, e.g.
# /path/to/.venv/lib/python3.14/site-packages/torch * the CMake prefix inside
# that package, e.g. /path/to/.../site-packages/torch/share/cmake * the
# TorchConfig directory, e.g. /path/to/.../site-packages/torch/share/cmake/Torch
# Leave empty to import torch from Python3_EXECUTABLE and discover the package.
set(TORCH_PYTHON_PREFIX
    ""
    CACHE
      PATH
      "Optional Torch Python package directory, CMake prefix, or TorchConfig directory"
)

if(ENABLE_TORCH)
  message(STATUS "Enabling Torch interface")

  set(MC_TORCH_PACKAGE_DIR "")
  set(MC_TORCH_LIB_DIR "")
  set(MC_TORCH_INCLUDE_DIRS "")
  set(MC_TORCH_COMPILE_DEFINITIONS "")

  if(TORCH_PYTHON_PREFIX)
    if(EXISTS "${TORCH_PYTHON_PREFIX}/include" AND EXISTS
                                                   "${TORCH_PYTHON_PREFIX}/lib")
      # User supplied the torch Python package directory.
      set(MC_TORCH_PACKAGE_DIR "${TORCH_PYTHON_PREFIX}")
    elseif(EXISTS "${TORCH_PYTHON_PREFIX}/TorchConfig.cmake")
      # User supplied .../share/cmake/Torch.
      get_filename_component(_MC_TORCH_CMAKE_DIR "${TORCH_PYTHON_PREFIX}"
                             DIRECTORY)
      get_filename_component(_MC_TORCH_SHARE_DIR "${_MC_TORCH_CMAKE_DIR}"
                             DIRECTORY)
      get_filename_component(MC_TORCH_PACKAGE_DIR "${_MC_TORCH_SHARE_DIR}"
                             DIRECTORY)
    elseif(EXISTS "${TORCH_PYTHON_PREFIX}/Torch/TorchConfig.cmake")
      # User supplied .../share/cmake.
      get_filename_component(_MC_TORCH_SHARE_DIR "${TORCH_PYTHON_PREFIX}"
                             DIRECTORY)
      get_filename_component(MC_TORCH_PACKAGE_DIR "${_MC_TORCH_SHARE_DIR}"
                             DIRECTORY)
    else()
      message(
        FATAL_ERROR
          "TORCH_PYTHON_PREFIX='${TORCH_PYTHON_PREFIX}' was provided, but it does not look like a Torch Python package directory, "
          "a Torch CMake prefix, or a TorchConfig directory.")
    endif()
  else()
    execute_process(
      COMMAND "${Python3_EXECUTABLE}" -c
              "import os, torch; print(os.path.dirname(torch.__file__))"
      RESULT_VARIABLE MC_TORCH_DETECT_RESULT
      OUTPUT_VARIABLE MC_TORCH_PACKAGE_DIR
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_VARIABLE MC_TORCH_DETECT_ERROR)
    if(NOT MC_TORCH_DETECT_RESULT EQUAL 0 OR NOT MC_TORCH_PACKAGE_DIR)
      message(
        FATAL_ERROR
          "ENABLE_TORCH=ON, but torch could not be imported from '${Python3_EXECUTABLE}'.\n"
          "Install torch in that uv environment or pass -DTORCH_PYTHON_PREFIX=/path/to/site-packages/torch."
      )
    endif()
  endif()

  if(NOT EXISTS "${MC_TORCH_PACKAGE_DIR}/include"
     OR NOT EXISTS "${MC_TORCH_PACKAGE_DIR}/lib")
    message(
      FATAL_ERROR
        "Resolved Torch package directory '${MC_TORCH_PACKAGE_DIR}' does not contain both include/ and lib/ directories."
    )
  endif()

  set(MC_TORCH_LIB_DIR "${MC_TORCH_PACKAGE_DIR}/lib")

  list(APPEND MC_TORCH_INCLUDE_DIRS "${MC_TORCH_PACKAGE_DIR}/include"
       "${MC_TORCH_PACKAGE_DIR}/include/torch/csrc/api/include")

  foreach(_MC_TORCH_OPTIONAL_INCLUDE_DIR "${MC_TORCH_PACKAGE_DIR}/include/TH"
                                         "${MC_TORCH_PACKAGE_DIR}/include/THC")
    if(EXISTS "${_MC_TORCH_OPTIONAL_INCLUDE_DIR}")
      list(APPEND MC_TORCH_INCLUDE_DIRS "${_MC_TORCH_OPTIONAL_INCLUDE_DIR}")
    endif()
  endforeach()

  find_library(
    TORCH_CPU_LIBRARY
    NAMES torch_cpu
    PATHS "${MC_TORCH_LIB_DIR}"
    NO_DEFAULT_PATH)
  if(NOT TORCH_CPU_LIBRARY)
    message(FATAL_ERROR "Could not find libtorch_cpu in '${MC_TORCH_LIB_DIR}'")
  endif()

  find_library(
    C10_LIBRARY
    NAMES c10
    PATHS "${MC_TORCH_LIB_DIR}"
    NO_DEFAULT_PATH)
  if(NOT C10_LIBRARY)
    message(FATAL_ERROR "Could not find libc10 in '${MC_TORCH_LIB_DIR}'")
  endif()

  # Mirror PyTorch's libstdc++ ABI setting without using TorchConfig.cmake.
  execute_process(
    COMMAND "${Python3_EXECUTABLE}" -c
            "import torch; print(int(torch._C._GLIBCXX_USE_CXX11_ABI))"
    RESULT_VARIABLE MC_TORCH_ABI_RESULT
    OUTPUT_VARIABLE MC_TORCH_CXX11_ABI
    OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(MC_TORCH_ABI_RESULT EQUAL 0 AND MC_TORCH_CXX11_ABI MATCHES "^[01]$")
    list(APPEND MC_TORCH_COMPILE_DEFINITIONS
         "_GLIBCXX_USE_CXX11_ABI=${MC_TORCH_CXX11_ABI}")
  else()
    message(
      WARNING
        "Could not determine PyTorch _GLIBCXX_USE_CXX11_ABI setting; using compiler default"
    )
  endif()

  message(STATUS "Torch package dir: ${MC_TORCH_PACKAGE_DIR}")
  message(STATUS "Torch include dirs: ${MC_TORCH_INCLUDE_DIRS}")
  message(STATUS "Torch lib dir:      ${MC_TORCH_LIB_DIR}")
  message(STATUS "Torch CPU library:  ${TORCH_CPU_LIBRARY}")
  message(STATUS "C10 library:        ${C10_LIBRARY}")
  message(STATUS "Torch ABI defs:     ${MC_TORCH_COMPILE_DEFINITIONS}")
endif()

# Interval Library Configuration
message(STATUS "--------------------------------------------------------")
message(STATUS "Active Interval Library Backend: ${MC_INTERVAL_LIBRARY}")
message(STATUS "--------------------------------------------------------")

set(INTERVAL_LIBRARIES "")
set(INTERVAL_INCLUDE_DIRS "")
set(INTERVAL_DEFINITIONS "")
set(INTERVAL_COMPILE_OPTIONS "")

if(MC_INTERVAL_LIBRARY STREQUAL "BOOST")
  list(APPEND INTERVAL_DEFINITIONS MC__USE_BOOST)
  # Boost headers are already in Boost_INCLUDE_DIRS, which we add globally or to
  # target
elseif(MC_INTERVAL_LIBRARY STREQUAL "PROFIL")
  if(NOT DEFINED PROFIL_HOME)
    if(DEFINED ENV{PROFIL_HOME})
      set(PROFIL_HOME $ENV{PROFIL_HOME})
    else()
      message(
        FATAL_ERROR
          "PROFIL_HOME not set. Please set PROFIL_HOME environment variable or cmake variable."
      )
    endif()
  endif()
  list(APPEND INTERVAL_INCLUDE_DIRS ${PROFIL_HOME}/include)
  list(
    APPEND
    INTERVAL_LIBRARIES
    -L${PROFIL_HOME}/lib
    ProfilPackages
    Profil
    Bias
    lr)
  list(APPEND INTERVAL_DEFINITIONS MC__USE_PROFIL)
elseif(MC_INTERVAL_LIBRARY STREQUAL "FILIB")
  if(NOT DEFINED FILIB_HOME)
    if(DEFINED ENV{FILIB_HOME})
      set(FILIB_HOME $ENV{FILIB_HOME})
    else()
      message(
        FATAL_ERROR
          "FILIB_HOME not set. Please set FILIB_HOME environment variable or cmake variable."
      )
    endif()
  endif()
  list(APPEND INTERVAL_INCLUDE_DIRS ${FILIB_HOME}/include
       ${FILIB_HOME}/include/interval)
  list(APPEND INTERVAL_LIBRARIES -L${FILIB_HOME}/lib prim)
  list(APPEND INTERVAL_DEFINITIONS MC__USE_FILIB)
  list(APPEND INTERVAL_COMPILE_OPTIONS -frounding-math)
elseif(MC_INTERVAL_LIBRARY STREQUAL "NONVERIFIED")
  # No interval library
else()
  message(
    FATAL_ERROR
      "Invalid MC_INTERVAL_LIBRARY: ${MC_INTERVAL_LIBRARY}. Must be one of BOOST, PROFIL, FILIB, NONVERIFIED."
  )
endif()

# MC Library (Interface)
add_library(mc INTERFACE)

# Include directories
target_include_directories(
  mc
  INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src/mc>
    $<INSTALL_INTERFACE:include>
    # ${CMAKE_CURRENT_SOURCE_DIR}/src/3rdparty/boost
    # ${CMAKE_CURRENT_SOURCE_DIR}/src/3rdparty/fadbad++
    # ${CMAKE_CURRENT_SOURCE_DIR}/src/3rdparty/cpplapack-2015.05.11-1/include
    ${Boost_INCLUDE_DIRS}
    ${ARMADILLO_INCLUDE_DIRS}
    ${INTERVAL_INCLUDE_DIRS})

# Compile definitions
target_compile_definitions(
  mc INTERFACE MC__USE_THREAD MC__USE_TADIFF MC__USE_ARMADILLO
               ${INTERVAL_DEFINITIONS})

if(MC__USE_FADBAD)
  target_compile_definitions(mc INTERFACE MC__USE_FADBAD)
endif()
if(NOT MC_ARMA_WRAPPER)
  target_compile_definitions(
    mc INTERFACE ARMA_DONT_USE_WRAPPER ARMA_USE_LAPACK ARMA_USE_BLAS ARMA_DONT_USE_ARPACK
                 ARMA_DONT_USE_SUPERLU)
endif()

# Match the classical Make warning flags and add backend-specific compile
# options such as -frounding-math only when required, e.g. with FILIB.
# MSVC compilers flood the build log;
# -Wvla (2026-12-21): MC++ uses no variable-length array since 5.1.1 -- they
# are not C++, and MSVC refuses them, where GCC and Clang accept them without
# a word under -Wall. The warning keeps a new one from coming back unnoticed.
if(MSVC)
  target_compile_options(mc INTERFACE ${INTERVAL_COMPILE_OPTIONS})
else()
  target_compile_options(
    mc INTERFACE -Wall -Wvla -Wno-misleading-indentation -Wno-unknown-pragmas
                 -Wno-parentheses -Wno-return-type ${INTERVAL_COMPILE_OPTIONS})
endif()

# Link libraries
if(MC_ARMA_WRAPPER)
  target_link_libraries(mc INTERFACE ${ARMADILLO_LIBRARIES})
endif()
target_link_libraries(mc INTERFACE ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES}
                                   ${INTERVAL_LIBRARIES})

if(ENABLE_TORCH)
  # SYSTEM: searched after the pybind11 include directory of pymcpp, so that the pybind11
  # bundled in torch/include does not replace the one the module is built with.
  target_include_directories(mc SYSTEM INTERFACE ${MC_TORCH_INCLUDE_DIRS})
  target_compile_definitions(mc INTERFACE MC__USE_TORCH
                                          ${MC_TORCH_COMPILE_DEFINITIONS})
  target_link_libraries(mc INTERFACE ${TORCH_CPU_LIBRARY} ${C10_LIBRARY})
endif()

# PyMC Library

# Explicitly list sources as per pymcpp.mk
set(PYMCPP_SOURCES
    src/pymcpp/mcfunc.cpp
    src/pymcpp/interval.cpp
    src/pymcpp/mccormick.cpp
    src/pymcpp/specbnd.cpp
    src/pymcpp/tmodel.cpp
    src/pymcpp/cmodel.cpp
    src/pymcpp/scmodel.cpp
    src/pymcpp/sicmodel.cpp
    src/pymcpp/supmodel.cpp
    src/pymcpp/polimage.cpp
    src/pymcpp/ellimage.cpp
    src/pymcpp/smon.cpp
    src/pymcpp/spoly.cpp
    src/pymcpp/ffdep.cpp
    src/pymcpp/ffinv.cpp
    src/pymcpp/ffunc.cpp
    src/pymcpp/ffmon.cpp
    src/pymcpp/ffpoly.cpp
    src/pymcpp/spolybnd.cpp
    src/pymcpp/squad.cpp
    src/pymcpp/ffspoly.cpp
    src/pymcpp/slift.cpp
    src/pymcpp/fflin.cpp
    src/pymcpp/netio.cpp
    src/pymcpp/ann.cpp
    src/pymcpp/kan.cpp
    src/pymcpp/annfit.cpp
    src/pymcpp/kanfit.cpp
    src/pymcpp/ffdagext.cpp
    src/pymcpp/ffvect.cpp
    src/pymcpp/ffcustom.cpp
    src/pymcpp/ffdet.cpp
    src/pymcpp/ffsymmat.cpp
    src/pymcpp/ocbase.cpp
    src/pymcpp/pymcpp.cpp)

pybind11_add_module(pymcpp ${PYMCPP_SOURCES})

# Keep pybind11's include directory -- the vendored copy, or the pybind11 found -- ahead of the copy that PyTorch
# bundles in its include directory (pybind11 3.1 with torch 2.15), which a Torch-enabled build adds to the target mc.
if(PYMCPP_VENDORED_PYBIND11)
  target_include_directories(
    pymcpp BEFORE PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/extern/pybind11/include")
elseif(pybind11_INCLUDE_DIRS)
  # The include directory of an imported pybind11 is a system one (-isystem), which compilers search after every -I
  # directory, Torch's included, whatever the order: make it an ordinary one, first
  set_target_properties(pymcpp PROPERTIES NO_SYSTEM_FROM_IMPORTED ON)
  target_include_directories(pymcpp BEFORE PRIVATE ${pybind11_INCLUDE_DIRS})
endif()

target_link_libraries(pymcpp PRIVATE mc)

# ABI fingerprint (2026-10-09): the binary layout of the classes that modules built on pymcpp share with it, built
# with pymcpp's OWN definitions (the same `mc` target, the same pybind11).  tools/abi/check_abi.py compares it with
# the fingerprint recorded for this minor version: a patch release must not change it (INSTALL.md, "Releasing").
# Not built by default:  cmake --build build --target abi_fingerprint
# (pybind11's headers use the Python C API inline, so the program links libpython: the embedding component, found
# for this target only -- the module itself needs no libpython.)
find_package(Python COMPONENTS Development.Embed QUIET)
add_executable(abi_fingerprint EXCLUDE_FROM_ALL tools/abi/abi_fingerprint.cpp)
target_link_libraries(abi_fingerprint PRIVATE mc pybind11::embed)
if(TARGET Python::Python)
  target_link_libraries(abi_fingerprint PRIVATE Python::Python)
endif()
if(PYMCPP_VENDORED_PYBIND11)
  target_include_directories(
    abi_fingerprint BEFORE PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/extern/pybind11/include")
elseif(pybind11_INCLUDE_DIRS)
  set_target_properties(abi_fingerprint PROPERTIES NO_SYSTEM_FROM_IMPORTED ON)
  target_include_directories(abi_fingerprint BEFORE PRIVATE ${pybind11_INCLUDE_DIRS})
endif()

if(ENABLE_TORCH
   AND MC_TORCH_LIB_DIR
   AND EXISTS "${MC_TORCH_LIB_DIR}")
  set_property(
    TARGET pymcpp
    APPEND
    PROPERTY BUILD_RPATH "${MC_TORCH_LIB_DIR}")
  set_property(
    TARGET pymcpp
    APPEND
    PROPERTY INSTALL_RPATH "${MC_TORCH_LIB_DIR}")
endif()

# Type stub: auto-generated at build time (not tracked in git). A compiled .so
# is opaque to editors, so after the module is linked we run pybind11-stubgen
# against the freshly-built extension to emit pymcpp.pyi and install it next to
# the .so, giving autocomplete/hover docs that always match the current
# bindings. pybind11-stubgen must be importable by the build interpreter.
#
# This step IMPORTS the freshly-built module, so it cannot run when
# cross-compiling. Pass -DPYMCPP_STUBS=OFF in that case.
option(PYMCPP_STUBS "Generate and install the .pyi type stub" ON)

# PYMCPP_STUBS is a cached option: it records what the user ASKED for, not whether it can be done.  Probe the
# build interpreter here, at configure time, and keep the verdict in a separate normal variable.  Without this
# probe a missing pybind11-stubgen only shows up as a POST_BUILD failure AFTER pymcpp has linked, and because a
# failed POST_BUILD command fails the target, make then DELETES the freshly-built module -- a hard build
# failure at 100% for an artefact that has no effect at run time.
set(_pymcpp_stubs_ok ${PYMCPP_STUBS})
if(PYMCPP_STUBS)
  execute_process(
    COMMAND "${Python3_EXECUTABLE}" -c "import pybind11_stubgen"
    RESULT_VARIABLE _pymcpp_stubgen_rc
    OUTPUT_QUIET ERROR_QUIET)
  if(NOT _pymcpp_stubgen_rc EQUAL 0)
    set(_pymcpp_stubs_ok OFF)
    message(WARNING
      "pybind11-stubgen is not importable by ${Python3_EXECUTABLE} -- the pymcpp.pyi type stub will not be "
      "generated or installed.  The extension module itself is unaffected: the stub only gives editors and "
      "type checkers something to read, since a compiled .so is opaque to them.  To enable it:\n"
      "    pip install pybind11-stubgen\n"
      "    uv pip install --python ${Python3_EXECUTABLE} pybind11-stubgen\n"
      "Pass -DPYMCPP_STUBS=OFF to silence this warning.")
  endif()
endif()

if(_pymcpp_stubs_ok)
  set(_stub_out ${CMAKE_CURRENT_BINARY_DIR}/stubs)
  # PYTHONPATH entries are joined with ";" on Windows and ":" elsewhere.
  if(WIN32)
    set(_stub_pathsep "$<SEMICOLON>")
  else()
    set(_stub_pathsep ":")
  endif()
  add_custom_command(
    TARGET pymcpp
    POST_BUILD
    COMMAND
      ${CMAKE_COMMAND} -E env
      "PYTHONPATH=$<TARGET_FILE_DIR:pymcpp>${_stub_pathsep}$ENV{PYTHONPATH}"
      ${Python3_EXECUTABLE} -m pybind11_stubgen pymcpp -o ${_stub_out}
    BYPRODUCTS ${_stub_out}/pymcpp.pyi
    COMMENT "Generating pymcpp.pyi type stub"
    VERBATIM)
endif()

# Installation

# Direct CMake installs default to: ${CMAKE_INSTALL_PREFIX}/include   for MC++
# headers ${CMAKE_INSTALL_PREFIX}/lib       for the compiled pymcpp extension
# module ${CMAKE_INSTALL_PREFIX}/notebook  for notebooks
#
# For wheel builds with scikit-build-core, override PYMCPP_INSTALL_DIR with
# -DPYMCPP_INSTALL_DIR=. and select only the python_modules component.
set(PYMCPP_INSTALL_DIR
    "lib"
    CACHE STRING "Installation directory for pymcpp module")
set(MCPP_NOTEBOOK_INSTALL_DIR
    "notebook"
    CACHE STRING "Installation directory for notebooks")

# Display the computed installation path for user confirmation
message(STATUS "--------------------------------------------------------")
message(
  STATUS "Installation Prefix (CMAKE_INSTALL_PREFIX): ${CMAKE_INSTALL_PREFIX}")
message(STATUS "Headers will be installed to: ${CMAKE_INSTALL_PREFIX}/include")
message(
  STATUS
    "pymcpp module will be installed to: ${CMAKE_INSTALL_PREFIX}/${PYMCPP_INSTALL_DIR}"
)
message(
  STATUS
    "Notebooks/scripts will be installed to: ${CMAKE_INSTALL_PREFIX}/${MCPP_NOTEBOOK_INSTALL_DIR}"
)
message(STATUS "--------------------------------------------------------")

# Install headers Explicitly list headers as per mc.mk
set(MC_HEADERS
    mcfunc.hpp
    mctime.hpp
    # mclapack.hpp
    mcop.hpp
    mcboost.hpp
    mcprofil.hpp
    mcfilib.hpp
    fdiff.hpp
    bdiff.hpp
    tdiff.hpp
    mcfadbad.hpp
    ocbase.hpp
    interval.hpp
    mccormick.hpp
    specbnd.hpp
    supmodel.hpp
    pwcu.hpp
    pwlu.hpp
    ellipsoid.hpp
    ellimage.hpp
    polimage.hpp
    polymodel.hpp
    tmodel.hpp
    cmodel.hpp
    smon.hpp
    scmodel.hpp
    sicmodel.hpp
    ffdep.hpp
    ffinv.hpp
    ffunc.hpp
    ffexpr.hpp
    slift.hpp
    spoly.hpp
    spolybnd.hpp
    squad.hpp
    ocbase.hpp
    fflin.hpp
    ffpwlu.hpp
    ffspoly.hpp
    ffvect.hpp
    ffhome.hpp
    ffextern.hpp
    ffdagext.hpp
    ffmap.hpp
    ann.hpp
    ffmlp.hpp
    annfit.hpp
    kan.hpp
    kanfit.hpp
    netio.hpp
    ffcustom.hpp
    ffdet.hpp
    ffsymmat.hpp)

# Prefix headers with source path
set(MC_HEADERS_FULL "")
foreach(HEADER ${MC_HEADERS})
  list(APPEND MC_HEADERS_FULL "src/mc/${HEADER}")
endforeach()

install(
  FILES ${MC_HEADERS_FULL}
  DESTINATION include
  COMPONENT headers)

# Install pymcpp into ${CMAKE_INSTALL_PREFIX}/${PYMCPP_INSTALL_DIR}.
install(
  TARGETS pymcpp
  DESTINATION ${PYMCPP_INSTALL_DIR}
  COMPONENT python_modules)

# Install the type stub next to the module so editors pick it up.  Tests the configure-time verdict, not the
# option, so a missing pybind11-stubgen does not leave install() looking for a stub that was never generated.
if(_pymcpp_stubs_ok)
  install(
    FILES ${CMAKE_CURRENT_BINARY_DIR}/stubs/pymcpp.pyi
    DESTINATION ${PYMCPP_INSTALL_DIR}
    COMPONENT python_modules)
endif()

# Install notebooks, if the notebook/ directory exists.
install(
  DIRECTORY notebook/
  DESTINATION ${MCPP_NOTEBOOK_INSTALL_DIR}
  COMPONENT notebooks
  OPTIONAL FILES_MATCHING
  PATTERN "*.ipynb"
  PATTERN "*.md"
  PATTERN "*.toml"
  PATTERN "*.lock"
  PATTERN "*.python-version")

# Examples
if(ENABLE_EXAMPLES)
  file(GLOB_RECURSE EXAMPLE_SOURCES CONFIGURE_DEPENDS
       "${CMAKE_CURRENT_SOURCE_DIR}/test/*.cpp")

  foreach(SOURCE_FILE IN LISTS EXAMPLE_SOURCES)

    # FADBAD-specific examples require MC__USE_FADBAD.
    if(SOURCE_FILE MATCHES "/test/FADBAD/" AND NOT MC__USE_FADBAD)
      continue()
    endif()

    get_filename_component(EXEC_NAME "${SOURCE_FILE}" NAME_WE)
    add_executable("${EXEC_NAME}" "${SOURCE_FILE}")
    target_link_libraries("${EXEC_NAME}" PRIVATE mc)
  endforeach()
endif()

# ------------------------------------------------------------------------------------------------------------------
# `make check` (or `cmake --build build --target check`): the release gate, as in CRONOS -- the pieces that
# already exist on their own, run in order against the freshly built module, stopping at the first failure.
#   1. the version written in eight places agrees (tools/ci/check_version.py);
#   2. the ABI fingerprint matches the one recorded for this minor version (tools/abi/check_abi.py), the rule
#      INSTALL.md's "Releasing" states: a class shared with dependent modules may not change within a minor;
#   3. the type stub pymcpp.pyi parses as Python, when the build writes one (PYMCPP_STUBS);
#   4. the Python checks (src/pymcpp/check_*.py) pass against the built pymcpp;
#   5. Doxygen produces the pages with no warning (WARN_AS_ERROR), when Doxygen is installed.
# The notebooks in notebook/ are not part of the gate: they print rather than assert, so a reviewer of the
# output, not the exit status, is what they need.  (2026-10-29)
# A script exits non-zero when one of its checks fails, which stops the target.  (2026-10-26)
find_package(Doxygen QUIET OPTIONAL_COMPONENTS dot)
set(_mc_check_scripts
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_ffgraph.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_polimage.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_ffextern.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_ffmap.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_ffdet.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_fflogdet.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_fftrinv.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_ffeig.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_ffpoly.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_ffspoly.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_squad.py
    ${CMAKE_CURRENT_SOURCE_DIR}/src/pymcpp/check_scmodel.py)
set(_mc_check_commands
    COMMAND ${CMAKE_COMMAND} -E echo "== check_version.py"
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/ci/check_version.py ${CMAKE_CURRENT_SOURCE_DIR}
    COMMAND ${CMAKE_COMMAND} -E echo "== check_abi.py"
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/abi/check_abi.py $<TARGET_FILE:abi_fingerprint>)
# The type stub must be valid Python, or editors and type checkers reject it: pybind11-stubgen writes what the bindings
# declare, an argument without a default after arguments with one included, which Python refuses (CRONOS's
# FFModel.add_equation, 2026-12-10).
if(_pymcpp_stubs_ok)
  list(APPEND _mc_check_commands
       COMMAND ${CMAKE_COMMAND} -E echo "== pymcpp.pyi parses as Python"
       COMMAND ${Python3_EXECUTABLE} -c
               "import ast, sys$<SEMICOLON> ast.parse(open(sys.argv[1], encoding='utf-8').read(), sys.argv[1])"
               "${CMAKE_CURRENT_BINARY_DIR}/stubs/pymcpp.pyi")
endif()
foreach(_s IN LISTS _mc_check_scripts)
  get_filename_component(_n "${_s}" NAME)
  list(APPEND _mc_check_commands
       COMMAND ${CMAKE_COMMAND} -E echo "== ${_n}"
       COMMAND ${CMAKE_COMMAND} -E env "PYTHONPATH=$<TARGET_FILE_DIR:pymcpp>" ${Python3_EXECUTABLE} ${_s})
endforeach()
if(DOXYGEN_FOUND)
  set(_mc_dox_chk "${CMAKE_CURRENT_BINARY_DIR}/MC++-check.dox")
  file(WRITE "${_mc_dox_chk}"
       "@INCLUDE = ${CMAKE_CURRENT_SOURCE_DIR}/docs/doxygen/MC++.dox\nOUTPUT_DIRECTORY = ${CMAKE_CURRENT_BINARY_DIR}/doc-check\n"
       "GENERATE_HTML = YES\nGENERATE_LATEX = NO\nQUIET = YES\nWARN_AS_ERROR = FAIL_ON_WARNINGS_PRINT\n")
  list(APPEND _mc_check_commands
       COMMAND ${CMAKE_COMMAND} -E echo "== doxygen, no warning allowed"
       COMMAND ${DOXYGEN_EXECUTABLE} "${_mc_dox_chk}")
else()
  list(APPEND _mc_check_commands
       COMMAND ${CMAKE_COMMAND} -E echo "== doxygen: not found, skipped -- install it for the full check")
endif()
# `make doc` (or `cmake --build build --target doc`): the C++ API documentation, generated by Doxygen from the
# headers and docs/doxygen/MC++.txt into <build>/doc/html -- open index.html.  It needs no other target and no Python.  Unlike
# step 5 of `check`, warnings do not stop it, so an older Doxygen than the Doxyfile's (1.15) still produces the pages,
# after notices about the tags it does not know.  Without Graphviz's `dot`, the pages come without the diagrams.
if(DOXYGEN_FOUND)
  set(_mc_dox_doc "${CMAKE_CURRENT_BINARY_DIR}/MC++-doc.dox")
  set(_mc_dox_doc_text
      "@INCLUDE = ${CMAKE_CURRENT_SOURCE_DIR}/docs/doxygen/MC++.dox\nOUTPUT_DIRECTORY = ${CMAKE_CURRENT_BINARY_DIR}/doc\n"
      "GENERATE_HTML = YES\nGENERATE_LATEX = NO\nQUIET = YES\n")
  if(NOT TARGET Doxygen::dot)
    list(APPEND _mc_dox_doc_text "HAVE_DOT = NO\n")
  endif()
  file(WRITE "${_mc_dox_doc}" ${_mc_dox_doc_text})
  add_custom_target(doc
    COMMAND ${DOXYGEN_EXECUTABLE} "${_mc_dox_doc}"
    COMMAND ${CMAKE_COMMAND} -E echo "C++ documentation: ${CMAKE_CURRENT_BINARY_DIR}/doc/html/index.html"
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/docs/doxygen
    USES_TERMINAL
    VERBATIM
    COMMENT "MC++ C++ API documentation (Doxygen)")
else()
  add_custom_target(doc
    COMMAND ${CMAKE_COMMAND} -E echo "Doxygen not found: install Doxygen (and Graphviz for the diagrams), then re-run cmake"
    VERBATIM)
endif()

add_custom_target(check
  ${_mc_check_commands}
  DEPENDS pymcpp abi_fingerprint
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/docs/doxygen
  USES_TERMINAL
  VERBATIM                       # every argument shell-quoted: a message with parentheses broke /bin/sh without it
  COMMENT "MC++ release checks")
