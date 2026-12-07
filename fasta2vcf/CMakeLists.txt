cmake_minimum_required(VERSION 3.16)
project(fasta2vcf VERSION 2.0.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

option(F2V_FULL_STATIC "link a fully static executable (glibc included)" OFF)
set(F2V_SANITIZE "" CACHE STRING "address;undefined | thread")

include(ExternalProject)
set(TP ${CMAKE_SOURCE_DIR}/third_party)

# ---------------------------------------------------------------- minimap2
# 使用上游 Makefile 构建 libminimap2.a，保留其 SSE2/SSE4.1 运行时分派
# 与 aarch64 NEON 选择逻辑；不使用 -march=native。
set(MM2_VER 2.31)
set(MM2_SHA256 c1351de6319c123369c2f4f37ba0ccf18c7ace47e2b1c0a35e30056b4a3bd9c9)
set(MM2_MAKE_ARGS CC=${CMAKE_C_COMPILER} "CFLAGS=-g -O2 -Wall -fno-omit-frame-pointer")
if(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64|arm64")
  list(APPEND MM2_MAKE_ARGS arm_neon=1 aarch64=1)
elseif(NOT CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|i[3-6]86")
  message(FATAL_ERROR "unsupported CPU architecture: ${CMAKE_SYSTEM_PROCESSOR}")
endif()
ExternalProject_Add(minimap2_ext
  URL ${TP}/minimap2-${MM2_VER}.tar.bz2
  URL_HASH SHA256=${MM2_SHA256}
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
  CONFIGURE_COMMAND ""
  BUILD_IN_SOURCE 1
  BUILD_COMMAND $(MAKE) ${MM2_MAKE_ARGS} libminimap2.a
  INSTALL_COMMAND ""
  BUILD_BYPRODUCTS <SOURCE_DIR>/libminimap2.a)
ExternalProject_Get_Property(minimap2_ext SOURCE_DIR)
set(MM2_DIR ${SOURCE_DIR})

# ---------------------------------------------------------------- htslib
# 仅需 VCF/BCF/BGZF/索引功能：关闭网络、插件、CRAM 的 bz2/lzma 编解码。
set(HTS_VER 1.25)
set(HTS_SHA256 158c271e4e2986bb2dd11283b640edc10c56695b293df77a109ce99480303730)
ExternalProject_Add(htslib_ext
  URL ${TP}/htslib-${HTS_VER}.tar.bz2
  URL_HASH SHA256=${HTS_SHA256}
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
  BUILD_IN_SOURCE 1
  CONFIGURE_COMMAND ./configure CC=${CMAKE_C_COMPILER} "CFLAGS=-g -O2"
      --disable-bz2 --disable-lzma --disable-libcurl --disable-gcs --disable-s3
      --disable-plugins --without-libdeflate
  BUILD_COMMAND $(MAKE) lib-static
  INSTALL_COMMAND ""
  BUILD_BYPRODUCTS <SOURCE_DIR>/libhts.a)
ExternalProject_Get_Property(htslib_ext SOURCE_DIR)
set(HTS_DIR ${SOURCE_DIR})

# ---------------------------------------------------------------- system libs
find_package(Threads REQUIRED)
find_library(ZLIB_STATIC NAMES libz.a z)
if(NOT ZLIB_STATIC)
  message(FATAL_ERROR "zlib not found (install zlib1g-dev / zlib-devel)")
endif()

add_library(minimap2 STATIC IMPORTED)
set_target_properties(minimap2 PROPERTIES IMPORTED_LOCATION ${MM2_DIR}/libminimap2.a)
add_dependencies(minimap2 minimap2_ext)
add_library(hts STATIC IMPORTED)
set_target_properties(hts PROPERTIES IMPORTED_LOCATION ${HTS_DIR}/libhts.a)
add_dependencies(hts htslib_ext)

set(F2V_COMMON_FLAGS -Wall -Wextra -Wno-unused-parameter)
set(F2V_LINK_FLAGS)
if(F2V_SANITIZE)
  list(APPEND F2V_COMMON_FLAGS -fsanitize=${F2V_SANITIZE} -fno-omit-frame-pointer -g)
  list(APPEND F2V_LINK_FLAGS -fsanitize=${F2V_SANITIZE})
endif()
if(F2V_FULL_STATIC)
  list(APPEND F2V_LINK_FLAGS -static)
else()
  list(APPEND F2V_LINK_FLAGS -static-libstdc++ -static-libgcc)
endif()

add_library(f2vcore STATIC
  src/utils/common.cpp
  src/utils/config.cpp
  src/utils/ui.cpp
  src/io/fasta.cpp
  src/io/gvcf.cpp
  src/io/schmutzi.cpp
  src/io/sample_cache.cpp
  src/aligner/aligner.cpp
  src/genotype/haplotype.cpp
  src/genotype/calls.cpp
  src/genotype/call_builder.cpp
  src/cohort/cohort.cpp
  src/variant/vcf_writer.cpp
  src/pipeline.cpp)
target_include_directories(f2vcore PUBLIC src ${MM2_DIR} ${HTS_DIR})
target_compile_options(f2vcore PRIVATE ${F2V_COMMON_FLAGS})
target_compile_definitions(f2vcore PUBLIC F2V_VERSION="${PROJECT_VERSION}"
  F2V_MM2_VERSION="${MM2_VER}" F2V_HTS_VERSION="${HTS_VER}")
target_link_libraries(f2vcore PUBLIC minimap2 hts ${ZLIB_STATIC} m Threads::Threads)
add_dependencies(f2vcore minimap2_ext htslib_ext)

add_executable(fasta2vcf src/main.cpp)
target_link_libraries(fasta2vcf PRIVATE f2vcore ${F2V_LINK_FLAGS})
target_compile_options(fasta2vcf PRIVATE ${F2V_COMMON_FLAGS})
add_executable(gvcf2vcf src/main_gvcf.cpp)
target_link_libraries(gvcf2vcf PRIVATE f2vcore ${F2V_LINK_FLAGS})
target_compile_options(gvcf2vcf PRIVATE ${F2V_COMMON_FLAGS})
add_executable(schmutzi2vcf src/main_schmutzi.cpp)
target_link_libraries(schmutzi2vcf PRIVATE f2vcore ${F2V_LINK_FLAGS})
target_compile_options(schmutzi2vcf PRIVATE ${F2V_COMMON_FLAGS})

# ---------------------------------------------------------------- tests
add_executable(f2v_unit_tests tests/unit_tests.cpp)
target_link_libraries(f2v_unit_tests PRIVATE f2vcore ${F2V_LINK_FLAGS})
target_compile_options(f2v_unit_tests PRIVATE ${F2V_COMMON_FLAGS})
add_executable(f2v_simulate tests/simulate.cpp)
target_link_libraries(f2v_simulate PRIVATE f2vcore ${F2V_LINK_FLAGS})
add_executable(f2v_validate tests/validate.cpp)
target_link_libraries(f2v_validate PRIVATE f2vcore ${F2V_LINK_FLAGS})
target_compile_options(f2v_validate PRIVATE ${F2V_COMMON_FLAGS})
add_executable(f2v_compare benchmark/compare.cpp)
target_link_libraries(f2v_compare PRIVATE f2vcore ${F2V_LINK_FLAGS})
