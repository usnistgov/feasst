cmake_minimum_required (VERSION 3.15)
project (FEASST)
set (CMAKE_CXX_STANDARD 14)
cmake_policy(SET CMP0042 NEW) # removes warning about macosx_rpath
set(FEASST_VERSION 0.26.0)

# set path to XDR if using xtc plugin
set(XDRFILE_DIR "$ENV{HOME}/software/xdrfile-1.1b/build")

option(EV "Enable developer tools (feasst/dev/tools/depend.py and compiler debug)" OFF)
option(USE_GTEST "Use gtest" OFF)
option(USE_CCACHE "Use ccache to speed up builds" ON)
option(USE_PCH "Precompile standard library and gtest headers to speed up builds" ON)
option(USE_OPENMP "Use OpenMP" ON)
option(USE_SPHINX "Use SPHINX for documentation" OFF)
option(USE_GCOV "Use Coverage" OFF)
option(USE_FFTW "Use FFTW" OFF)
option(USE_PYBIND11 "Use PYBIND11" ON)
option(USE_PIP "Use PIP" ON)
option(USE_MPI "Use MPI" OFF)
option(USE_HEADER_CHECK "Use stand-alone header check (requires cleanup)" OFF)
set(FFTW_DIR "$ENV{HOME}/software/fftw-3.3.10/build/")
option(USE_NETCDF "Use NetCDF" OFF)
set(NETCDF_DIR "$ENV{HOME}/local")
set(FEASST_ARCH "" CACHE STRING "Processor given to the compiler as -march (e.g., x86-64-v3 for AVX2, or native). The executable may not run on older processors.")
if (NOT DEFINED FEASST_VERBOSE_LEVEL)
  set (FEASST_VERBOSE_LEVEL "3")
endif()

# If you would like to use the python interface, you may need to specify the
# python library and include path variables below. If not specified then
# CMake attempts to find the libraries on its own.
option(SET_PYTHON_PATH "Manually define PYTHON_INCLUDE_DIR and PYTHON_LIBRARY" OFF)

if (CMAKE_SYSTEM_PROCESSOR MATCHES "(x86)|(X86)|(amd64)|(AMD64)")
  add_compile_definitions(IS_X86)
endif ()

# List the plugins to compile.
if (NOT FEASST_PLUGINS)
  #set(FEASST_PLUGINS "threads")
  #set(FEASST_PLUGINS "threads;utils")
  #set(FEASST_PLUGINS "threads;utils;math")
  #set(FEASST_PLUGINS "threads;utils;math;configuration")
  #set(FEASST_PLUGINS "threads;utils;math;configuration;system")
  #set(FEASST_PLUGINS "threads;utils;math;configuration;system;opt_lj;steppers;models;monte_carlo;actions")
  set(FEASST_PLUGINS "threads;utils;math;configuration;system;opt_lj;steppers;monte_carlo;actions;models;mayer;patch;example;shape;confinement;chain;flat_histogram;charge;morph;cluster;prefetch;egce;beta_expanded;aniso;gibbs;model_expanded;server;many_body;rxvb")
else()
  # Note: "cmake -DEV=ON" must be enabled if FEASST_PLUGINS are changed in order to update feasst.h
  set(EV ON)
endif()

if (EV)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -Wall -pedantic -g -pthread")
  #set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -pedantic -g -pthread -fanalyzer")
  #set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -Wall -pg -g") #profile
  message("Enabling FEASST Developer Tools.")
else (EV)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -pthread")
endif (EV)

# Link-time optimization is the default, except for developers (EV), who
# rebuild often and may want the plugin libraries.
if (EV)
  set(USE_LTO_DEFAULT OFF)
else (EV)
  set(USE_LTO_DEFAULT ON)
endif (EV)
option(USE_LTO "Link all plugins into each executable with link-time optimization, without plugin libraries" ${USE_LTO_DEFAULT})

if (FEASST_ARCH)
  # Without fused multiply-adds, the results do not depend on the processor, and
  # different visitors agree on which pairs are within the cutoff.
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=${FEASST_ARCH} -ffp-contract=off")
endif()

# MPI
if (USE_MPI)
  set(FEASST_PLUGINS "${FEASST_PLUGINS};mpi")
endif (USE_MPI)

# print plugins
string (REPLACE ";" " " FEASST_PLUGINS_STR "${FEASST_PLUGINS}")
message(${FEASST_PLUGINS_STR})
file(WRITE "${CMAKE_BINARY_DIR}/plugins.txt" "${FEASST_PLUGINS_STR}")

# CMAKE plugins in the cmake directory
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_SOURCE_DIR}/dev/cmake)

# XDR Library
list (FIND FEASST_PLUGINS "xtc" _index)
if (${_index} GREATER -1)
  message("USING XDRFILE")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DXDRFILE_H_ -DCPLUSPLUS")
  include_directories("${XDRFILE_DIR}/include/xdrfile")
  set(EXTRA_LIBS "${EXTRA_LIBS} -L${XDRFILE_DIR}/lib -lxdrfile")
endif()

# GCOV
if (USE_GCOV)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O0 -fprofile-arcs -ftest-coverage")
  include(CodeCoverage)
  setup_target_for_coverage(coverage unittest coverage --gtest_filter=-*LONG)
endif (USE_GCOV)

# FFTW
if (USE_FFTW)
  set(FEASST_PLUGINS "${FEASST_PLUGINS};fftw")
#  message("USING FFTW")
#  find_package(PkgConfig REQUIRED)
#  pkg_search_module(FFTW REQUIRED fftw3 IMPORTED_TARGET)
#  include_directories(PkgConfig::FFTW)
#  link_libraries(PkgConfig::FFTW)
  configure_file(${CMAKE_SOURCE_DIR}/dev/cmake/downloadFindFFTW.cmake.in findFFTW-download/CMakeLists.txt)
  execute_process(COMMAND ${CMAKE_COMMAND} -G "${CMAKE_GENERATOR}" .
          RESULT_VARIABLE result
          WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/findFFTW-download )
  if(result)
    message(FATAL_ERROR "CMake step for findFFTW failed: ${result}")
  else()
    message("CMake step for findFFTW completed (${result}).")
  endif()
  execute_process(COMMAND ${CMAKE_COMMAND} --build .
          RESULT_VARIABLE result
          WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/findFFTW-download )
  if(result)
    message(FATAL_ERROR "Build step for findFFTW failed: ${result}")
  endif()

  set(findFFTW_DIR ${CMAKE_CURRENT_BINARY_DIR}/findFFTW-src)

  set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${findFFTW_DIR}")
  set(CMAKE_PREFIX_PATH "${FFTW_DIR}")
  find_package(FFTW)
  if(FFTW_FOUND)
    message("FFTW FOUND")
    include_directories(${FFTW_INCLUDE_DIRS})
    link_libraries(${FFTW_LIBRARIES})
  else(FFTW_FOUND)
    message("FFTW NOT FOUND")
  endif(FFTW_FOUND)
endif (USE_FFTW)

# NetCDF
if (USE_NETCDF)
  message("USING NETCDF")
  find_package(PkgConfig REQUIRED)
  set(CMAKE_PREFIX_PATH "${NETCDF_DIR}")
  pkg_search_module(ZLIB REQUIRED zlib IMPORTED_TARGET)
  link_libraries(PkgConfig::ZLIB)
  pkg_search_module(NETCDF REQUIRED netcdf IMPORTED_TARGET)
  link_libraries(PkgConfig::NETCDF)
  pkg_search_module(NETCDFCXX4 REQUIRED netcdf-cxx4 IMPORTED_TARGET)
  link_libraries(PkgConfig::NETCDFCXX4)
endif (USE_NETCDF)

#strip leading whitespace from EXTRA_LIBS
string(REGEX REPLACE "^ " "" EXTRA_LIBS "${EXTRA_LIBS}")

set(EXECUTABLE_OUTPUT_PATH "bin")

# OMP
if(POLICY CMP0012)
  cmake_policy(SET CMP0012 NEW)
  endif()
if (USE_OPENMP)
  find_package(OpenMP)
  if(OPENMP_FOUND)
    message("OpenMP found")
    include_directories(${OpenMP_C_INCLUDE_DIR})
    if(${OpenMP_CXX_INCLUDE_DIRS})
      include_directories( ${OpenMP_CXX_INCLUDE_DIRS} )
    endif()
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
  endif()
endif()

if (EV OR USE_HEADER_CHECK)
  # prep feasst.h (and documentation)
  execute_process(
    COMMAND python3 ${CMAKE_SOURCE_DIR}/dev/tools/depend.py -s ${CMAKE_SOURCE_DIR} --update_doc 0 --check_headers ${USE_HEADER_CHECK}
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    RESULT_VARIABLE EXIT_CODE
  )

  if (NOT ${EXIT_CODE} EQUAL 0)
      message(FATAL_ERROR "There was a problem generating feasst.h using the following command: \"python3 ../dev/tools/depend.py -s ../\" Ensure that python3 is available, and try to run this command manually to report any issues to the developers.")
  endif()
endif (EV OR USE_HEADER_CHECK)

if (EV)
  execute_process(
    COMMAND python3 ${CMAKE_SOURCE_DIR}/dev/tools/analyze_public_interface.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    RESULT_VARIABLE EXIT_CODE
  )

  if (NOT ${EXIT_CODE} EQUAL 0)
      message(FATAL_ERROR "There was a problem generating public_[description,particles].json using the following command: \"python3 ../dev/tools/analyze_public_interface.py\" Ensure that python3 is available, and try to run this command manually to report any issues to the developers.")
  endif()

  execute_process(
    COMMAND python3 ${CMAKE_SOURCE_DIR}/dev/tools/inheritance.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    RESULT_VARIABLE EXIT_CODE
  )

  if (NOT ${EXIT_CODE} EQUAL 0)
      message(FATAL_ERROR "There was a problem generating public_factories.json using the following command: \"python3 ../dev/tools/inheritance.py\" Ensure that python3 is available, and try to run this command manually to report any issues to the developers.")
  endif()

  execute_process(
    COMMAND python3 ${CMAKE_SOURCE_DIR}/src/feasst/menu.py --particles public_particles.txt --descripts public_description.json --factory public_factories.json --load ${CMAKE_SOURCE_DIR}/src/feasst/data/menu.json
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    RESULT_VARIABLE EXIT_CODE
  )

  if (NOT ${EXIT_CODE} EQUAL 0)
      message(FATAL_ERROR "There was a problem generating /feasst/feasst/data/menu.json using the following command: \"python3 ../feasst/menu.py\"")
  endif()
endif (EV)

# Each plugin is a shared library, and link-time optimization cannot inline the
# functions of one shared library in another. Thus, USE_LTO compiles the plugins
# as objects that are linked directly into the executables and the python module.
# The pip install always uses LTO, and then does not install the plugin libraries.
if (USE_PIP AND SKBUILD)
  set(USE_LTO ON)
endif()
include(CheckCXXCompilerFlag)
if (USE_LTO)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT HAS_IPO OUTPUT IPO_ERROR LANGUAGES CXX)
  if (NOT HAS_IPO)
    message(WARNING "Link-time optimization is not supported, so USE_LTO is OFF: ${IPO_ERROR}")
    set(USE_LTO OFF)
  endif()
  # Before CMake 3.24, GCC is given -flto, which links in serial.
  set(CMAKE_REQUIRED_FLAGS "-flto=auto")
  check_cxx_compiler_flag("-flto=auto" HAS_FLTO_AUTO)
  unset(CMAKE_REQUIRED_FLAGS)
endif()
# Without pip, USE_LTO links all plugins into one shared library, feasstlib,
# so that other projects (e.g., tutorial/CMakeLists.txt) can link FEASST.
set(FEASST_LTO_LIB OFF)
if (USE_LTO AND NOT USE_PIP)
  set(FEASST_LTO_LIB ON)
endif()
set(FEASST_LIB_TYPE SHARED)
if (USE_LTO)
  set(FEASST_LIB_TYPE OBJECT)
endif()
if (UNIX AND NOT APPLE AND (NOT USE_LTO OR FEASST_LTO_LIB))
  # Within a library, call functions directly instead of allowing other
  # libraries to replace them.
  check_cxx_compiler_flag("-fno-semantic-interposition" HAS_NO_SEMANTIC_INTERPOSITION)
  if (HAS_NO_SEMANTIC_INTERPOSITION)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fno-semantic-interposition")
  endif()
  set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -Wl,-Bsymbolic-functions")
endif()

# Precompiled headers need CMake 3.16
set(FEASST_USE_PCH OFF)
set(FEASST_PCH_HEADER "${CMAKE_SOURCE_DIR}/dev/cmake/pch_std.h")
if (USE_PCH AND NOT CMAKE_VERSION VERSION_LESS 3.16 AND EXISTS "${FEASST_PCH_HEADER}")
  set(FEASST_USE_PCH ON)
endif()

# FEASST plugins
set (FEASST_PLUGIN_DIR "${CMAKE_SOURCE_DIR}/plugin")
include_directories (${FEASST_PLUGIN_DIR})
foreach (PLUGIN ${FEASST_PLUGINS})
  set(PLUGIN_DIR "${FEASST_PLUGIN_DIR}/${PLUGIN}")
  # create CMAKE_FEASST_PLUGIN_DIRS for Doxygen
  set(CMAKE_FEASST_PLUGIN_DIRS "${CMAKE_FEASST_PLUGIN_DIRS} ${PLUGIN_DIR}/include")
  file (GLOB src_cpp "${PLUGIN_DIR}/src/*.cpp")
  add_library (feasst${PLUGIN} ${FEASST_LIB_TYPE} ${src_cpp})
  if (USE_LTO)
    set_property(TARGET feasst${PLUGIN} PROPERTY INTERPROCEDURAL_OPTIMIZATION ON)
    if (FEASST_LTO_LIB OR (USE_PIP AND USE_PYBIND11))
      # the objects are also linked into a shared library or python module
      set_target_properties(feasst${PLUGIN} PROPERTIES POSITION_INDEPENDENT_CODE ON)
    endif()
  endif()
  target_link_libraries(feasst${PLUGIN} ${EXTRA_LIBS})
  if (OPENMP_FOUND)
    target_link_libraries(feasst${PLUGIN} OpenMP::OpenMP_CXX)
  endif()
  if (FEASST_USE_PCH)
    # all plugin libraries share the precompiled header of the first one,
    # which requires them to have the same definitions
    set_target_properties(feasst${PLUGIN} PROPERTIES DEFINE_SYMBOL "")
    if (NOT FEASST_PCH_TARGET)
      set(FEASST_PCH_TARGET feasst${PLUGIN})
      target_precompile_headers(feasst${PLUGIN} PRIVATE ${FEASST_PCH_HEADER})
    else()
      target_precompile_headers(feasst${PLUGIN} REUSE_FROM ${FEASST_PCH_TARGET})
    endif()
  endif()
endforeach (PLUGIN)

# HWH fix this: clang seems to require these dependencies but g++ does not... ?

# utils
list (FIND FEASST_PLUGINS "utils" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstutils feasstthreads ${CMAKE_DL_LIBS})
endif()

# math
list (FIND FEASST_PLUGINS "math" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstmath feasstutils)
endif()

# configuration
list (FIND FEASST_PLUGINS "configuration" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstconfiguration feasstmath)
endif()

# system
list (FIND FEASST_PLUGINS "system" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstsystem feasstconfiguration)
endif()

# opt_lj
list (FIND FEASST_PLUGINS "opt_lj" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstopt_lj feasstsystem)
endif()

# monte_carlo
list (FIND FEASST_PLUGINS "monte_carlo" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstmonte_carlo feasstsystem)
endif()

# actions
list (FIND FEASST_PLUGINS "actions" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstactions feasstmonte_carlo feasststeppers)
endif()

# steppers
list (FIND FEASST_PLUGINS "steppers" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasststeppers feasstmonte_carlo)
endif()

# models
list (FIND FEASST_PLUGINS "models" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstmodels feasstsystem feasstexample)
endif()

# mayer
list (FIND FEASST_PLUGINS "mayer" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstmayer feasstmonte_carlo)
endif()

# patch
list (FIND FEASST_PLUGINS "patch" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstpatch feasstmonte_carlo feasstmayer)
endif()

# example
list (FIND FEASST_PLUGINS "example" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstexample feasstsystem feasstmonte_carlo feasststeppers)
endif()

# shape
list (FIND FEASST_PLUGINS "shape" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstshape feasstmath)
endif()

# confinement
list (FIND FEASST_PLUGINS "confinement" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstconfinement feasstmonte_carlo feasstshape)
endif()

# cluster
list (FIND FEASST_PLUGINS "cluster" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstcluster feasstmonte_carlo)
endif()

# chain
list (FIND FEASST_PLUGINS "chain" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstchain feasstmonte_carlo feasstcluster feasstgibbs)
endif()

# flat_histogram
list (FIND FEASST_PLUGINS "flat_histogram" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstflat_histogram feasstmonte_carlo feasststeppers feasstthreads feasstactions)
endif()

# charge
list (FIND FEASST_PLUGINS "charge" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstcharge feasstmonte_carlo)
endif()

# morph
list (FIND FEASST_PLUGINS "morph" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstmorph feasstchain feasstflat_histogram feasstcharge feasstgibbs)
endif()

# prefetch
list (FIND FEASST_PLUGINS "prefetch" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstprefetch feasstmonte_carlo feasstthreads)
endif()

# egce
list (FIND FEASST_PLUGINS "egce" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstegce feasstflat_histogram)
endif()

# beta_expanded
list (FIND FEASST_PLUGINS "beta_expanded" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstbeta_expanded feasstflat_histogram)
endif()

# aniso
list (FIND FEASST_PLUGINS "aniso" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstaniso feasstmonte_carlo feasstmodels)
endif()

# gibbs
list (FIND FEASST_PLUGINS "gibbs" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstgibbs feasstmonte_carlo)
endif()

# model_expanded
list (FIND FEASST_PLUGINS "model_expanded" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstmodel_expanded feasstflat_histogram)
endif()

# many_body
list (FIND FEASST_PLUGINS "many_body" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstmany_body feasstsystem)
endif()

# server
list (FIND FEASST_PLUGINS "server" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstserver feasstmonte_carlo)
endif()

# rxvb
list (FIND FEASST_PLUGINS "rxvb" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstrxvb feasstcluster feasstmorph)
endif()

# mpi
list (FIND FEASST_PLUGINS "mpi" _index)
if (${_index} GREATER -1)
  find_package(MPI REQUIRED)
  target_link_libraries(feasstmpi feasstmonte_carlo MPI::MPI_CXX)
endif()

# fftw
list (FIND FEASST_PLUGINS "fftw" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstfftw feasstmonte_carlo)
endif()

# netcdf
list (FIND FEASST_PLUGINS "netcdf" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstnetcdf feasstmonte_carlo)
endif()

# xtc
list (FIND FEASST_PLUGINS "xtc" _index)
if (${_index} GREATER -1)
  target_link_libraries(feasstxtc feasstsystem)
endif()

# CCACHE
if (USE_CCACHE)
  find_program(CCACHE_PROGRAM ccache)
  if(CCACHE_PROGRAM)
    message("CCACHE FOUND")
    if (FEASST_USE_PCH)
      # without this sloppiness, ccache does not cache compiles that use a
      # precompiled header
      set_property(GLOBAL PROPERTY RULE_LAUNCH_COMPILE "env CCACHE_SLOPPINESS=pch_defines,time_macros,include_file_mtime,include_file_ctime ${CCACHE_PROGRAM}")
    else()
      set_property(GLOBAL PROPERTY RULE_LAUNCH_COMPILE "${CCACHE_PROGRAM}")
    endif()
  endif(CCACHE_PROGRAM)
endif(USE_CCACHE)

# SPHINX
if (USE_SPHINX)
  set(USE_PYBIND11 OFF)
  set(USE_PIP OFF)
  find_package(Doxygen REQUIRED)
  if(DOXYGEN_FOUND)
    #message("Doxygen found")
    configure_file(${CMAKE_SOURCE_DIR}/dev/sphinx/Doxyfile.in ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile @ONLY)
    add_custom_target(doxygen
    ${DOXYGEN_EXECUTABLE} ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    COMMENT "Generating API documentation with Doxygen" VERBATIM
    )
  endif(DOXYGEN_FOUND)

  find_package(Sphinx REQUIRED)

  # set(SPHINX_THEME "nature")
  set(SPHINX_THEME "sphinx_rtd_theme")

  # configured documentation tools and intermediate build results
  set(BINARY_BUILD_DIR "${CMAKE_CURRENT_BINARY_DIR}/_build")

  # Sphinx cache with pickled ReST documents
  set(SPHINX_CACHE_DIR "${CMAKE_CURRENT_BINARY_DIR}/_doctrees")

  # HTML output directory
  set(SPHINX_HTML_DIR "${CMAKE_CURRENT_BINARY_DIR}/html")

  # LATEX output directory
  set(SPHINX_LATEX_DIR "${CMAKE_CURRENT_BINARY_DIR}/latex")

  file(READ "${CMAKE_CURRENT_SOURCE_DIR}/tutorial/example.sh" FEASST_EXAMPLE)
  file(READ "${CMAKE_CURRENT_SOURCE_DIR}/tutorial/restart.sh" FEASST_RESTART)
  set(FEASST_EXAMPLE "    ${FEASST_EXAMPLE}")
  string(REGEX REPLACE "\n" "\n    " FEASST_EXAMPLE "${FEASST_EXAMPLE}")
  set(FEASST_RESTART "    ${FEASST_RESTART}")
  string(REGEX REPLACE "\n" "\n    " FEASST_RESTART "${FEASST_RESTART}")
  file(READ "${CMAKE_CURRENT_SOURCE_DIR}/tutorial/test.py" FEASST_PYTHON_EX)
  set(FEASST_PYTHON_EX "    ${FEASST_PYTHON_EX}")
  string(REGEX REPLACE "\n" "\n    " FEASST_PYTHON_EX "${FEASST_PYTHON_EX}")

  configure_file(
    "${CMAKE_SOURCE_DIR}/dev/sphinx/pyproject.toml.in"
    "${CMAKE_SOURCE_DIR}/pyproject.toml"
    @ONLY)

  configure_file(
    "${CMAKE_SOURCE_DIR}/dev/sphinx/conf.py.in"
    "${BINARY_BUILD_DIR}/conf.py"
    @ONLY)

  # README.rst (GitHub), README_html.rst (docs) and README_pypi.md from one source
  configure_file(
    "${CMAKE_SOURCE_DIR}/dev/sphinx/README.rst.in"
    "${BINARY_BUILD_DIR}/README.rst.in"
    @ONLY)
  find_package(Python 3.8 REQUIRED COMPONENTS Interpreter)
  execute_process(
    COMMAND ${Python_EXECUTABLE} ${CMAKE_SOURCE_DIR}/dev/tools/readme.py
      ${BINARY_BUILD_DIR}/README.rst.in ${CMAKE_SOURCE_DIR}
    RESULT_VARIABLE README_RESULT)
  if (README_RESULT)
    message(FATAL_ERROR "dev/tools/readme.py failed")
  endif()

  # copy favicon, leave notice and extended layout
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_static/favicon.ico ${BINARY_BUILD_DIR}/favicon.ico COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_static/leave_notice.js ${BINARY_BUILD_DIR}/_static/leave_notice.js COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_static/redirect_alert.js ${BINARY_BUILD_DIR}/_static/redirect_alert.js COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_static/feasst.css ${BINARY_BUILD_DIR}/_static/feasst.css COPYONLY)
  # used if these files cannot be loaded from NIST
  foreach (NIST_ASSET nist-combined.css nist_logo_centered_rev.svg)
    configure_file(
      ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_static/${NIST_ASSET} ${BINARY_BUILD_DIR}/_static/${NIST_ASSET} COPYONLY)
  endforeach ()
  # Include the newest MathJax 4 in the docs, so that equations are also shown offline.
  # tex-svg.js has the fonts and most of TeX. Add the extensions of any other commands that are used.
  # Without these files, conf.py loads MathJax from the web.
  set(MATHJAX_URL "https://cdn.jsdelivr.net/npm/mathjax@4" CACHE STRING "Address of MathJax for the docs")
  set(MATHJAX_DIR ${BINARY_BUILD_DIR}/_static/mathjax)
  foreach (MATHJAX_FILE tex-svg.js input/tex/extensions/boldsymbol.js)
    file(DOWNLOAD ${MATHJAX_URL}/${MATHJAX_FILE} ${MATHJAX_DIR}/${MATHJAX_FILE} TIMEOUT 60 STATUS MATHJAX_STATUS)
    list(GET MATHJAX_STATUS 0 MATHJAX_ERROR)
    if (MATHJAX_ERROR)
      message(WARNING "The docs will not show equations offline, because MathJax was not downloaded: ${MATHJAX_STATUS}")
      file(REMOVE_RECURSE ${MATHJAX_DIR})
      break()
    endif ()
  endforeach ()
  # for agents, at the root of the website
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/llms.txt ${BINARY_BUILD_DIR}/_extra/llms.txt COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/src/feasst/.agents/skills/feasst/SKILL.md ${BINARY_BUILD_DIR}/_extra/SKILL.md COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_templates/layout.html ${BINARY_BUILD_DIR}/_templates/layout.html COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_templates/footer.html ${BINARY_BUILD_DIR}/_templates/footer.html COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_templates/breadholder.html ${BINARY_BUILD_DIR}/_templates/breadholder.html COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_templates/breadcrumbs.html ${BINARY_BUILD_DIR}/_templates/breadcrumbs.html COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_templates/boilerplate-header.html ${BINARY_BUILD_DIR}/_templates/boilerplate-header.html COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/_build/_templates/boilerplate-footer.html ${BINARY_BUILD_DIR}/_templates/boilerplate-footer.html COPYONLY)
  configure_file(
    ${CMAKE_SOURCE_DIR}/dev/sphinx/refs.bib ${BINARY_BUILD_DIR}/refs.bib COPYONLY)

  add_custom_target(html ALL
    ${SPHINX_EXECUTABLE}
        -q -E -j auto -b html  # -E: reread all files so every warning is reported
        -c "${BINARY_BUILD_DIR}"
        -d "${SPHINX_CACHE_DIR}"
        "../"
        "${SPHINX_HTML_DIR}"
    COMMENT "Building HTML documentation with Sphinx")

  add_dependencies(html doxygen)

  add_custom_target(latex ALL
    ${SPHINX_EXECUTABLE}
        -q -j auto -b latex
        -c "${BINARY_BUILD_DIR}"
        -d "${SPHINX_CACHE_DIR}"
        "../"
        "${SPHINX_LATEX_DIR}"
    COMMENT "Building LATEX documentation with Sphinx")

  add_dependencies(latex doxygen)

  add_custom_target(pdf ALL
    ${CMAKE_COMMAND} -E chdir "${SPHINX_LATEX_DIR}" make
    COMMENT "Building PDF from LATEX documentation with Sphinx")

  add_dependencies(pdf latex)

endif (USE_SPHINX)

# GTEST
if (USE_GTEST)
  message("USING GTEST")
  enable_testing()
  file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/tmp")
  # Exact googletest release (1.17+ needs C++17). Never track main: it breaks often.
  include(FetchContent)
  if (POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW) # extracted files get the extraction time
  endif()
  FetchContent_Declare(googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.16.0.tar.gz
    URL_HASH SHA256=78c676fc63881529bf97bf9d45948d905a66833fbfa5318ea2cd7478cb98f399)
  set(gtest_force_shared_crt ON CACHE BOOL "" FORCE) # keep parent's runtime on Windows
  set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(googletest)

  # Add test source files from each lib
  foreach (PLUGIN ${FEASST_PLUGINS})
    file(GLOB lib_test_src "${FEASST_PLUGIN_DIR}/${PLUGIN}/test/*.cpp")
    set(test_src ${test_src} ${lib_test_src})
  endforeach (PLUGIN)

  # Now simply link against gtest or gtest_main as needed. Eg
  add_executable(unittest ${test_src})
  target_link_libraries(unittest gtest_main ${EXTRA_LIBS})
  # Test code is mostly setup that runs once, while the simulation runs in the
  # plugin libraries, so less optimization of the tests saves compile time.
  # LTO builds (e.g., dev/tools/benchmark.py) keep the default optimization.
  set(FEASST_TEST_OPT "-Og" CACHE STRING "Optimization flags for unittest sources in non-LTO builds")
  if (NOT USE_LTO)
    separate_arguments(FEASST_TEST_OPT_LIST UNIX_COMMAND "${FEASST_TEST_OPT}")
    target_compile_options(unittest PRIVATE ${FEASST_TEST_OPT_LIST})
  endif()

  foreach (PLUGIN ${FEASST_PLUGINS})
    target_link_libraries(unittest feasst${PLUGIN})
  endforeach (PLUGIN)
  if (USE_LTO)
    set_property(TARGET unittest PROPERTY INTERPROCEDURAL_OPTIMIZATION ON)
    if (HAS_FLTO_AUTO)
      target_link_options(unittest PRIVATE -flto=auto)
    endif()
  endif()
  if (FEASST_USE_PCH)
    target_precompile_headers(unittest PRIVATE ${FEASST_PCH_HEADER} <gtest/gtest.h>)
  endif()
  add_test(NAME test COMMAND ./bin/unittest --gtest_shuffle --gtest_filter=-*LONG)

endif(USE_GTEST)

# build feasst library
if (FEASST_LTO_LIB)
  # One shared library of all plugin objects, optimized across plugins.
  add_library (feasstlib SHARED)
  foreach (PLUGIN ${FEASST_PLUGINS})
    target_link_libraries(feasstlib PRIVATE feasst${PLUGIN})
  endforeach (PLUGIN)
  target_link_libraries(feasstlib PUBLIC ${EXTRA_LIBS})
  target_include_directories(feasstlib INTERFACE
      $<BUILD_INTERFACE:${FEASST_PLUGIN_DIR}>
      $<INSTALL_INTERFACE:include>)
  set_property(TARGET feasstlib PROPERTY INTERPROCEDURAL_OPTIMIZATION ON)
  if (HAS_FLTO_AUTO)
    target_link_options(feasstlib PRIVATE -flto=auto)
  endif()
else()
  add_library (feasstlib INTERFACE)
  foreach (PLUGIN ${FEASST_PLUGINS})
    target_link_libraries(feasstlib INTERFACE feasst${PLUGIN})
  endforeach (PLUGIN)
  target_link_libraries(feasstlib INTERFACE ${EXTRA_LIBS})
endif()
#list (FIND FEASST_PLUGINS "mpi" _index)
#if (${_index} GREATER -1)
#  message("linking mpi")
#  target_link_libraries(feasstlib INTERFACE MPI::MPI_CXX)
#endif()

# set the install location (default: in the binary build directory)"
if (USE_PIP)
  # do nothing
else (USE_PIP)
  set(USE_PYBIND11 OFF)
  set(CMAKE_INSTALL_PREFIX "${CMAKE_BINARY_DIR}")
endif (USE_PIP)

# install library inside the binary "build" directory
#file (WRITE ${CMAKE_BINARY_DIR}/feasst.h "")
foreach (PLUGIN ${FEASST_PLUGINS})
  target_include_directories(feasst${PLUGIN} INTERFACE
      $<BUILD_INTERFACE:${FEASST_PLUGIN_DIR}/${PLUGIN}/include>
      $<INSTALL_INTERFACE:include/${PLUGIN}/include>)
  file(GLOB feasst_headers "${FEASST_PLUGIN_DIR}/${PLUGIN}/include/*.h")
  if (NOT USE_PIP)
    install(FILES ${feasst_headers} DESTINATION include/${PLUGIN}/include)
  endif()
  file(GLOB feasst_headers RELATIVE "${FEASST_PLUGIN_DIR}" "${FEASST_PLUGIN_DIR}/${PLUGIN}/include/*.h")
  # generate header feasst.h
#  foreach (HEADER ${feasst_headers})
#    file (APPEND ${CMAKE_BINARY_DIR}/feasst.h "#include \"${HEADER}\"\n")
#  endforeach (HEADER)
endforeach (PLUGIN)
#message(${CMAKE_SOURCE_DIR}/plugin/feasst/include/feasst.h)
#message(${CMAKE_CURRENT_BINARY_DIR}/feasst.h)
configure_file(
  ${CMAKE_SOURCE_DIR}/plugin/feasst/include/feasst.h ${CMAKE_CURRENT_BINARY_DIR}/feasst.h COPYONLY)
set(LIBDIR "lib")
set(BINDIR "bin")
if (USE_PIP)
  include(GNUInstallDirs) #sets CMAKE_INSTALL_LIBDIR
  set(LIBDIR ${CMAKE_INSTALL_LIBDIR})
  set(BINDIR ${CMAKE_INSTALL_BINDIR})
endif (USE_PIP)

# With USE_LTO, other projects link the single feasstlib, without plugin
# libraries. The pip install has neither.
if (NOT USE_LTO OR FEASST_LTO_LIB)
  if (NOT USE_LTO)
    foreach (PLUGIN ${FEASST_PLUGINS})
      install(TARGETS feasst${PLUGIN}
          EXPORT feasst-targets
          ARCHIVE DESTINATION ${LIBDIR}
          LIBRARY DESTINATION ${LIBDIR}
          RUNTIME DESTINATION ${BINDIR})
    endforeach (PLUGIN)
  endif()
  install(TARGETS feasstlib
      EXPORT feasst-targets
      ARCHIVE DESTINATION ${LIBDIR}
      LIBRARY DESTINATION ${LIBDIR}
      RUNTIME DESTINATION ${BINDIR})
  install(EXPORT feasst-targets
      FILE feasst-config.cmake
      DESTINATION lib/cmake/feasst)
endif()
if (NOT USE_PIP)
  install(FILES ${CMAKE_BINARY_DIR}/feasst.h DESTINATION include)
endif()

# make feasst text interpreter
list (FIND FEASST_PLUGINS "monte_carlo" _index)
if (${_index} GREATER -1)
  add_executable (feasst ${CMAKE_SOURCE_DIR}/plugin/feasst/src/feasst.cpp)
  target_link_libraries (feasst LINK_PUBLIC feasstlib)
  if (USE_LTO AND NOT FEASST_LTO_LIB)
    # objects are only linked by direct dependencies
    foreach (PLUGIN ${FEASST_PLUGINS})
      target_link_libraries (feasst LINK_PUBLIC feasst${PLUGIN})
    endforeach (PLUGIN)
    set_property(TARGET feasst PROPERTY INTERPROCEDURAL_OPTIMIZATION ON)
    if (HAS_FLTO_AUTO)
      target_link_options(feasst PRIVATE -flto=auto)
    endif()
  endif()
  # Classes are found by name when their plugin library is loaded. Linkers
  # that use --as-needed by default (e.g., Ubuntu) drop the plugins that the
  # executable does not otherwise reference (e.g., opt_lj).
  if (UNIX AND NOT APPLE)
    target_link_options(feasst PRIVATE "LINKER:--no-as-needed")
  endif()
#  add_executable (rst ${CMAKE_SOURCE_DIR}/plugin/feasst/src/restart.cpp)
#  target_link_libraries (rst LINK_PUBLIC feasstlib)
endif()
if (USE_PIP)
  install(TARGETS feasst DESTINATION ${SKBUILD_SCRIPTS_DIR})
endif (USE_PIP)

message("FEASST_VERBOSE_LEVEL ${FEASST_VERBOSE_LEVEL}")
add_definitions("-DFEASST_VERBOSE_LEVEL_=${FEASST_VERBOSE_LEVEL}")
add_definitions("-DFEASST_VERSION_=\"${FEASST_VERSION}\"")

if (USE_PIP)
  find_package(Python 3.8 REQUIRED COMPONENTS Interpreter Development.Module)
  # absolute path to site-packages, so the executable can find particle files
  execute_process(
    COMMAND ${Python_EXECUTABLE} -c "import sysconfig; print(sysconfig.get_path('platlib'))"
    OUTPUT_VARIABLE PYTHON_SITE_PACKAGES
    OUTPUT_STRIP_TRAILING_WHITESPACE)
  # find the data of a moved install (e.g., a wheel)
  set_property(SOURCE "${FEASST_PLUGIN_DIR}/utils/src/definitions.cpp" APPEND PROPERTY
    COMPILE_DEFINITIONS "FEASST_DIR_=\"${PYTHON_SITE_PACKAGES}/feasst/data\"" FEASST_PIP_)
else (USE_PIP)
  set_property(SOURCE "${FEASST_PLUGIN_DIR}/utils/src/definitions.cpp" APPEND PROPERTY
    COMPILE_DEFINITIONS "FEASST_DIR_=\"${CMAKE_SOURCE_DIR}\"")
  # avoid having to set LD_LIBRARY_PATH using RPATH
  # (pip links the plugins into the executable and python module)
  set(lib_path "${CMAKE_BINARY_DIR}")
  list(FIND CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES "${lib_path}" is_system)
  if ("${is_system}" STREQUAL "-1")
    set_target_properties(feasst feasstlib PROPERTIES
      INSTALL_RPATH_USE_LINK_PATH TRUE
      INSTALL_RPATH "${lib_path}")
    foreach (PLUGIN ${FEASST_PLUGINS})
      set_target_properties(feasst${PLUGIN} PROPERTIES
        INSTALL_RPATH_USE_LINK_PATH TRUE
        INSTALL_RPATH "${lib_path}")
    endforeach (PLUGIN)
  endif()
endif (USE_PIP)
if (USE_PIP)
    # install menu.json and particles
    install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/src/feasst/data/menu.json"
            DESTINATION "feasst/data")
    file (GLOB PARTICLE_FILES "${CMAKE_CURRENT_SOURCE_DIR}/particle/*.txt")
    #message ("PARTICLE_FILES ${PARTICLE_FILES}")
    install(FILES ${PARTICLE_FILES}
            DESTINATION "feasst/data/particle")
    if (EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/html/index.html")
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/html
              DESTINATION "feasst/data/")
    endif ()
    foreach (PLUGIN ${FEASST_PLUGINS})
      file (GLOB PARTICLE_FILES "${CMAKE_CURRENT_SOURCE_DIR}/plugin/${PLUGIN}/particle/*.txt")
      #message ("PARTICLE_FILES ${PARTICLE_FILES}")
      install(FILES ${PARTICLE_FILES}
              DESTINATION "feasst/data/plugin/${PLUGIN}/particle")
    endforeach (PLUGIN)
endif (USE_PIP)

# PYBIND11
if (USE_PYBIND11)
  set(PYBIND11_FINDPYTHON ON)
  find_package(pybind11 CONFIG REQUIRED)
  pybind11_add_module(_core MODULE ${CMAKE_SOURCE_DIR}/src/feasst/feasst.cpp)
  target_link_libraries(_core PRIVATE feasstlib)
  foreach (PLUGIN ${FEASST_PLUGINS})
    target_link_libraries(_core PRIVATE feasst${PLUGIN})
  endforeach (PLUGIN)
  if (USE_LTO)
    set_property(TARGET _core PROPERTY INTERPROCEDURAL_OPTIMIZATION ON)
    if (HAS_FLTO_AUTO)
      target_link_options(_core PRIVATE -flto=auto)
    endif()
  endif()
  install(TARGETS _core DESTINATION feasst)
endif (USE_PYBIND11)
