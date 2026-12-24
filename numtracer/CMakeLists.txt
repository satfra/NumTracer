cmake_minimum_required(VERSION 3.20)
project(NumTracer VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Default to a per-user prefix (same convention as DiFfRG: consumers say
# `find_package(NumTracer REQUIRED HINTS ~/.local/share/NumTracer)`), but never
# override an explicit -DCMAKE_INSTALL_PREFIX.
if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  set(CMAKE_INSTALL_PREFIX "$ENV{HOME}/.local/share/NumTracer"
      CACHE PATH "NumTracer install prefix" FORCE)
endif()

# Deliberately NO fast-math flags: `-ffast-math` / `-ffinite-math-only` assume no NaN/Inf and
# silently mask them — unacceptable for fRG kernels, where a NaN signals a real problem.
# (`-fno-math-errno` alone is NaN-safe, but its win is small.)
# -O3 except in Debug builds, so CMAKE_BUILD_TYPE=Debug really is unoptimised.
# CXX-only: once the GPU tests enable_language(CUDA), these must not leak into nvcc
# (-march=native is not an nvcc flag; CUDA targets get their own flags below).
# Directory-scoped, so nothing of it is exported to consumers of the installed package.
add_compile_options("$<$<AND:$<COMPILE_LANGUAGE:CXX>,$<NOT:$<CONFIG:Debug>>>:-O3>"
                    "$<$<COMPILE_LANGUAGE:CXX>:-march=native;-Wall;-Wextra>")

# Opt-in sanitizers for validation builds (off by default; never affects the shipped
# package). Accepts a semicolon list of sanitizer names, e.g.
#   cmake -S . -B build-asan -DNUMTRACER_SANITIZE="ADDRESS;UNDEFINED"
# Recognised: ADDRESS, UNDEFINED, THREAD, MEMORY (case-insensitive). When enabled we drop
# to -O1 and keep frame pointers so the reports carry clean, inlining-free stack traces;
# the flags go to both compile and link lines (sanitizer runtimes must be linked in).
set(NUMTRACER_SANITIZE "OFF" CACHE STRING
    "Sanitizers for CXX builds: OFF, or a list of ADDRESS;UNDEFINED;THREAD;MEMORY")
if(NOT NUMTRACER_SANITIZE STREQUAL "OFF")
  set(_nt_san_list "")
  foreach(_s IN LISTS NUMTRACER_SANITIZE)
    string(TOLOWER "${_s}" _s_lc)
    if(_s_lc STREQUAL "address")
      list(APPEND _nt_san_list "address")
    elseif(_s_lc STREQUAL "undefined")
      list(APPEND _nt_san_list "undefined")
    elseif(_s_lc STREQUAL "thread")
      list(APPEND _nt_san_list "thread")
    elseif(_s_lc STREQUAL "memory")
      list(APPEND _nt_san_list "memory")
    else()
      message(FATAL_ERROR "NUMTRACER_SANITIZE: unknown sanitizer '${_s}'")
    endif()
  endforeach()
  string(REPLACE ";" "," _nt_san "${_nt_san_list}")
  message(STATUS "NumTracer: sanitizers enabled (-fsanitize=${_nt_san}, -O1)")
  add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-O1;-g;-fno-omit-frame-pointer;-fsanitize=${_nt_san}>")
  add_link_options("-fsanitize=${_nt_san}")
endif()

# ##############################################################################
# The library: a compiled static library by default, header-only on opt-in
# ##############################################################################
#
# The build-time engine/generator (numeric contraction, SU(N) folding, lowering/CSE, polynomial
# arithmetic) is heavy, template/constexpr-dense header code. Compiled once into this static library
# its bodies no longer re-instantiate and -O2-optimise on every consumer/generator TU — which is what
# made every generation run pay a multi-second compile floor regardless of kernel size. The engine
# functions are declared in the headers and defined once in src/numtracer.cpp (see core/export.hpp).
# This affects only how the engine ships; the kernel it *emits* stays standalone header-only C++.

# The generator's parallel net fold (engine/generator_phases.hpp) spawns std::threads, and sun_net.hpp
# takes a std::mutex, so every binary that links the engine needs the platform thread library. On
# glibc >= 2.34 the pthread symbols are in libc and this is a no-op; on the older glibc that most
# clusters still run, libstdc++'s std::thread anchor references pthread_create/pthread_join and the
# link fails without -pthread. PUBLIC so tests, benchmarks and consumers all inherit it.
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

add_library(NumTracer STATIC src/numtracer.cpp)
add_library(NumTracer::NumTracer ALIAS NumTracer)
target_compile_features(NumTracer PUBLIC cxx_std_20)
target_link_libraries(NumTracer PUBLIC Threads::Threads)
target_include_directories(NumTracer PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
# No FMA contraction in the engine: with it, -march=native decides which products fuse, so the
# coefficients the generator emits depended on the build machine. Measured cost-neutral on the
# generator run. PRIVATE: consumers compile their kernels with their own flags.
target_compile_options(NumTracer PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>)

# Header-only fallback: same headers, but every engine function is `inline` and self-contained, so no
# `.a` link is needed. For pure-header or cross-toolchain use. A given binary must pick ONE mode across
# all its TUs (ODR); linking NumTracer::NumTracer is the default, this is the escape hatch.
add_library(numtracer_headeronly INTERFACE)
set_target_properties(numtracer_headeronly PROPERTIES EXPORT_NAME NumTracer_headeronly)
add_library(NumTracer::NumTracer_headeronly ALIAS numtracer_headeronly)
target_compile_features(numtracer_headeronly INTERFACE cxx_std_20)
target_link_libraries(numtracer_headeronly INTERFACE Threads::Threads)
target_compile_definitions(numtracer_headeronly INTERFACE NUMTRACER_HEADER_ONLY=1)
target_include_directories(numtracer_headeronly INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)

# ##############################################################################
# Install & export (headers + CMake package config; arch-independent)
# ##############################################################################

include(CMakePackageConfigHelpers)

install(DIRECTORY include/ DESTINATION include)
install(TARGETS NumTracer numtracer_headeronly EXPORT NumTracerTargets)
install(EXPORT NumTracerTargets NAMESPACE NumTracer::
        DESTINATION lib/cmake/NumTracer)

configure_package_config_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/cmake/NumTracerConfig.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/NumTracerConfig.cmake
  INSTALL_DESTINATION lib/cmake/NumTracer)
write_basic_package_version_file(
  ${CMAKE_CURRENT_BINARY_DIR}/NumTracerConfigVersion.cmake
  COMPATIBILITY SameMajorVersion ARCH_INDEPENDENT)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/NumTracerConfig.cmake
              ${CMAKE_CURRENT_BINARY_DIR}/NumTracerConfigVersion.cmake
              # offline kernel generation: the `numtrace` target + its cmake -P driver
              ${CMAKE_CURRENT_SOURCE_DIR}/cmake/NumTracerNumtrace.cmake
              ${CMAKE_CURRENT_SOURCE_DIR}/cmake/NumTracerNumtraceRun.cmake
        DESTINATION lib/cmake/NumTracer)

# ##############################################################################
# Mathematica package install (to $UserBaseDirectory/Applications, FunKit-style)
# ##############################################################################
#
# The Wolfram front-end (NumTrace / MakeNTKernel) installs beside FunKit so that
# `Needs["NumTracer`"]` works from anywhere. The Applications dir is queried from
# wolframscript at configure time; if no Wolfram installation is found the install
# is skipped with a warning (the C++ library install is unaffected).
option(NUMTRACER_INSTALL_MATHEMATICA
       "Install the Wolfram package to $UserBaseDirectory/Applications" ON)

if(NUMTRACER_INSTALL_MATHEMATICA)
  find_program(WolframLanguage_wolframscript_EXE NAMES wolframscript wolfram math)
  if(DEFINED ENV{WOLFRAM_SCRIPT})
    set(WolframLanguage_wolframscript_EXE $ENV{WOLFRAM_SCRIPT})
  endif()
  if(WolframLanguage_wolframscript_EXE)
    execute_process(
      COMMAND ${WolframLanguage_wolframscript_EXE} -script
              ${CMAKE_CURRENT_SOURCE_DIR}/cmake/get_wolfram_app_dir.m
      OUTPUT_VARIABLE WOLFRAM_APP_DIR
      OUTPUT_STRIP_TRAILING_WHITESPACE
      RESULT_VARIABLE _wolfram_rc)
    string(REPLACE "\n" "" WOLFRAM_APP_DIR "${WOLFRAM_APP_DIR}")
    if(_wolfram_rc EQUAL 0 AND WOLFRAM_APP_DIR)
      message(STATUS "Wolfram Language application directory: ${WOLFRAM_APP_DIR}")
      # Record the header install location for the package: the "Generate" backend
      # compiles the emitted generator with g++ against these headers.
      configure_file(${CMAKE_CURRENT_SOURCE_DIR}/cmake/NumTracerPaths.m.in
                     ${CMAKE_CURRENT_BINARY_DIR}/NumTracerPaths.m @ONLY)
      install(FILES mathematica/NumTracer.m
                    mathematica/DSL.m
                    mathematica/Frames.m
                    mathematica/SymmetryReduction.m
                    mathematica/CodegenCommon.m
                    mathematica/CodegenNets.m
                    mathematica/CodegenFrames.m
                    mathematica/CodegenRealProjection.m
                    mathematica/CodegenBuild.m
                    mathematica/CodegenProbe.m
                    mathematica/CodegenGenerator.m
                    mathematica/CodegenKernel.m
                    mathematica/FunKitAdapter.m
                    mathematica/DiFfRG_compat.m
                    mathematica/PacletInfo.m
                    ${CMAKE_CURRENT_BINARY_DIR}/NumTracerPaths.m
              DESTINATION ${WOLFRAM_APP_DIR}/NumTracer)
    else()
      message(WARNING "wolframscript found but querying $UserBaseDirectory/Applications "
                      "failed — skipping the Mathematica package install")
    endif()
  else()
    message(WARNING "wolframscript not found — skipping the Mathematica package install "
                    "(set the WOLFRAM_SCRIPT environment variable, or configure with "
                    "-DNUMTRACER_INSTALL_MATHEMATICA=OFF to silence this warning)")
  endif()
endif()

# ##############################################################################
# Tests & benchmarks (top-level builds only; off under add_subdirectory)
# ##############################################################################

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(NT_IS_TOP_LEVEL ON)
else()
  set(NT_IS_TOP_LEVEL OFF)
endif()
option(NUMTRACER_BUILD_TESTS "Build the NumTracer tests and benchmarks" ${NT_IS_TOP_LEVEL})

if(NUMTRACER_BUILD_TESTS)
  # The tests compile committed machine-generated kernels (tests/gen/, tests/refshim/). NumTracer's own
  # emitter now marks the unused-by-construction bits [[maybe_unused]] (see codegen/gen.hpp and
  # mathematica/CodegenKernel.m), so freshly regenerated NumTracer kernels are -Wunused clean. This fallback
  # covers the two remaining sources that are NOT fixable at build time: committed NumTracer kernels not
  # yet regenerated against the current emitter, and the FormTracer/FunKit-emitted oracle kernels
  # (external — we don't own their emitter). Silence just these two warnings for the internal test/bench
  # targets only — directory-scoped and CXX-only, so it never reaches the shipped library (added above),
  # the installed package, or nvcc; -Wall -Wextra otherwise stays in force.
  add_compile_options("$<$<COMPILE_LANGUAGE:CXX>:-Wno-unused-parameter;-Wno-unused-variable>")

  enable_testing()

  # nt_add_exe(<target> <source>... [EXCLUDE_FROM_ALL] [HEADER_ONLY] [INCLUDES <dir>...])
  #   An executable linked against the compiled engine (NumTracer::NumTracer), or against the
  #   header-only mode with HEADER_ONLY. INCLUDES are PRIVATE include directories.
  # nt_add_test(<target> <source>... NAME <test> [HEADER_ONLY] [INCLUDES <dir>...])
  #   nt_add_exe plus the one ctest that runs it without arguments, so a test binary cannot be
  #   built but never registered. Binaries backing several tests use nt_add_exe + add_test.
  function(nt_add_exe target)
    cmake_parse_arguments(PARSE_ARGV 1 A "EXCLUDE_FROM_ALL;HEADER_ONLY" "" "INCLUDES")
    set(_efa "")
    if(A_EXCLUDE_FROM_ALL)
      set(_efa EXCLUDE_FROM_ALL)
    endif()
    add_executable(${target} ${_efa} ${A_UNPARSED_ARGUMENTS})
    if(A_INCLUDES)
      target_include_directories(${target} PRIVATE ${A_INCLUDES})
    endif()
    if(A_HEADER_ONLY)
      target_link_libraries(${target} PRIVATE NumTracer::NumTracer_headeronly)
    else()
      target_link_libraries(${target} PRIVATE NumTracer::NumTracer)
    endif()
  endfunction()

  function(nt_add_test target)
    cmake_parse_arguments(PARSE_ARGV 1 A "HEADER_ONLY" "NAME" "INCLUDES")
    if(NOT A_NAME)
      message(FATAL_ERROR "nt_add_test(${target}): NAME is required")
    endif()
    set(_ho "")
    if(A_HEADER_ONLY)
      set(_ho HEADER_ONLY)
    endif()
    nt_add_exe(${target} ${A_UNPARSED_ARGUMENTS} ${_ho} INCLUDES ${A_INCLUDES})
    add_test(NAME ${A_NAME} COMMAND ${target})
  endfunction()

  # On-the-fly color-contraction.
  # Both read sun_net_detail (the SU(N) data builder), which only exists where the engine bodies are
  # compiled, so they build header-only.
  # f^{acd} f^{bcd} = C_A delta^{ab} = N delta^{ab}: SU(3) from the typed table, SU(5) from the
  # runtime construction.
  nt_add_exe(sun_contract tests/sun_contract.cpp HEADER_ONLY)
  add_test(NAME color_su3 COMMAND sun_contract 3)
  set_tests_properties(color_su3 PROPERTIES PASS_REGULAR_EXPRESSION "^3\n")
  add_test(NAME color_su5 COMMAND sun_contract 5)
  set_tests_properties(color_su5 PROPERTIES PASS_REGULAR_EXPRESSION "^5\n")
  nt_add_test(test_sun_tables tests/test_sun_tables.cpp NAME sun_tables HEADER_ONLY)

  # Numeric (matrix-product) contraction backend (engine/*, poly/*): Poly-entry gamma trace via 4x4
  # matrix products + projector index-sum, vs chiral_gamma_trace and direct numeric contraction;
  # validates the monomial-vs-non-monomial projector-atom cancellation. The Part-B correctness gate.
  nt_add_test(test_contract tests/test_contract.cpp NAME contract)

  # Projector identities for the numeric backend: transverse P_T and longitudinal P_L factors
  # (nprojT / nprojL) checked against the 4x4 oracle and the algebraic identities (P_T+P_L=δ,
  # idempotency, P_T·P_L=0, traces 3/1, transversality/longitudinality).
  nt_add_test(test_projector_identity tests/test_projector_identity.cpp NAME projector_identity)

  # Projector-algebra fusion (ndetail::fuse_projectors): same-momentum projectors sharing a dummy
  # index collapse pre-expansion — idempotency P·P→P / tr P, orthogonality L⟂{T,E,M}, E⟂M → 0;
  # structural folds (all symmetric slot variants, chains, traces, no-op negatives) + value-preserving.
  nt_add_test(test_projector_fusion tests/test_projector_fusion.cpp NAME projector_fusion)

  # Dressing-collection layer (poly/dressed_poly.hpp + the dressed contraction): DressedPoly arithmetic, the
  # dressing-free reduction (DressedPoly == Poly path, same emitted program), and a dressed quark line
  # collected-vs-distributed. The symbolic-dressing-collection correctness gate.
  nt_add_test(test_dressed_poly tests/test_dressed_poly.cpp NAME dressed_poly)

  # The build-time numeric colour/flavour net (network/sun_net.hpp): fundamental T^a, two groups,
  # vs analytic group factors.
  nt_add_test(test_col_numeric tests/test_col_numeric.cpp NAME col_numeric)

  # THE SUB-TERM DEDUP GATE — the only flow with real sub-term density (~7.5k contractions over ~820
  # distinct traces, 9x redundancy, longest per-net fold ~140). Every other committed flow has exactly
  # ONE sub-term per net, so the dedup's merge / trace cache / tree fold are no-ops there. Grades the
  # dedup-ON kernel against a dedup-OFF (NT_GEN_NO_DEDUP) control generated from the same derivation.
  nt_add_test(compare_zaaqbq1_small tests/refshim/compare_zaaqbq1_small.cpp NAME flow_zaaqbq1_small
              INCLUDES tests/gen tests/refshim)

  # THE GENERAL-FRAME (polyFrameSpec) GATE — the only flow off the unit-loop fast path: externals
  # parametrised by (S0,S1,SPhi) shape coordinates (the with_mesons lambda1L3D class). Minted radical
  # symbols, nsym 12, +/- duplicated momentum bases, dressed+complex traces — the mechanisms the
  # frame/sign levers touch, covered nowhere else. The two kernels live in subdirectories of tests/gen.
  nt_add_test(compare_lambda3d_small tests/refshim/compare_lambda3d_small.cpp NAME flow_lambda3d_small
              INCLUDES tests/gen/lambda3d tests/gen/lambda3d_ref tests/refshim)

  # Silent-corruption guards on paths no committed flow exercises: network::add refusing a complex
  # vector-sum coefficient (real-only Elem::vlc), and the empty colour net folding to the identity.
  nt_add_test(test_guards tests/test_guards.cpp NAME guards)

  # The user-facing layer: Frame (named symbols, automatic projector atoms, checked evaluation),
  # typed labels, SUN groups, and the lowered program run through interpret() against its polynomial.
  nt_add_test(test_frame tests/test_frame.cpp NAME frame)

  # The generator's sub-term dedup (engine/generator_phases.hpp): the balanced tree fold vs the left fold
  # it replaces, and every trace-cache regime. This is the ONLY test that sees the fold: the dedup
  # needs many sub-terms per net, and every flow in tests/gen has exactly one — so the flow tests and
  # even the codegen test are blind to it. Includes a work bound (a botched carry still returns the
  # right VALUE while quietly degenerating back into the left fold, which no value check can see).
  nt_add_test(test_generator_phases tests/test_generator_phases.cpp NAME generator_phases)
  nt_add_test(test_poly_cancel tests/test_poly_cancel.cpp NAME poly_cancel)

  # Header-only: search_variable_order lives behind NUMTRACER_DEFINE_BODIES.
  nt_add_test(test_lowering_norm tests/test_lowering_norm.cpp NAME lowering_norm HEADER_ONLY)
  nt_add_test(test_coeff_merge tests/test_coeff_merge.cpp NAME coeff_merge)
  nt_add_test(test_trace_table tests/test_trace_table.cpp NAME trace_table)

  # The device __noinline__ size gate. It was dead in production twice over, each time silently (a
  # dead gate emits a valid, merely all-inline kernel), so it needs a test that asserts it FIRES.
  # One process per mode: eff_decor reads NT_GEN_DEVICE / NT_GEN_NOINLINE_MIN /
  # NT_GEN_NOINLINE_TRACES once and caches them, because emission has to be consistent across every
  # function in a generator run. ENVIRONMENT is set explicitly on every case (including the empty
  # values on `host`) so an inherited variable in the developer's shell cannot flip a verdict.
  nt_add_exe(test_noinline_gate tests/test_noinline_gate.cpp)
  add_test(NAME noinline_gate_host COMMAND test_noinline_gate host)
  set_tests_properties(noinline_gate_host PROPERTIES
    ENVIRONMENT "NT_GEN_DEVICE=;NT_GEN_NOINLINE_MIN=;NT_GEN_NOINLINE_TRACES=")
  add_test(NAME noinline_gate_fires COMMAND test_noinline_gate fires)
  set_tests_properties(noinline_gate_fires PROPERTIES
    ENVIRONMENT "NT_GEN_DEVICE=1;NT_GEN_NOINLINE_MIN=;NT_GEN_NOINLINE_TRACES=")
  add_test(NAME noinline_gate_min0 COMMAND test_noinline_gate min0)
  set_tests_properties(noinline_gate_min0 PROPERTIES
    ENVIRONMENT "NT_GEN_DEVICE=1;NT_GEN_NOINLINE_MIN=0;NT_GEN_NOINLINE_TRACES=")
  add_test(NAME noinline_gate_off COMMAND test_noinline_gate off)
  set_tests_properties(noinline_gate_off PROPERTIES
    ENVIRONMENT "NT_GEN_DEVICE=1;NT_GEN_NOINLINE_MIN=off;NT_GEN_NOINLINE_TRACES=")
  add_test(NAME noinline_gate_forced COMMAND test_noinline_gate forced)
  set_tests_properties(noinline_gate_forced PROPERTIES
    ENVIRONMENT "NT_GEN_DEVICE=;NT_GEN_NOINLINE_MIN=;NT_GEN_NOINLINE_TRACES=1")

  # The rank-1 electric projector against the dense one, through the real contraction. The identity
  # is exact on paper; this asserts the ENGINE agrees, which is a different claim (different
  # elimination order, different atoms in the numerator, different unit-reduction path).
  # HEADER-ONLY on purpose: the two factor builders and contract_factors live behind
  # NUMTRACER_DEFINE_BODIES (they are engine internals, not exported entry points), and this test
  # has to reach both forms in ONE process. The header-only mode exists for exactly this and needs
  # no widening of the library's export surface.
  nt_add_test(test_rank1_proje tests/test_rank1_proje.cpp NAME rank1_proje HEADER_ONLY)

  # Phase-2 example 2: pion <- quark loop -> pion (Yukawa) — fundamental flavour x Dirac x colour.
  nt_add_test(compare_pion_quark tests/refshim/compare_pion_quark.cpp NAME flow_pion_quark
              INCLUDES tests/gen tests/refshim)

  # Phase-2 example 3: gluon <- quark loop -> gluon — fundamental colour via the numeric path.
  nt_add_test(compare_glu_quark tests/refshim/compare_glu_quark.cpp NAME flow_glu_quark
              INCLUDES tests/gen tests/refshim)

  nt_add_test(compare_zaqbq1 tests/refshim/compare_zaqbq1.cpp NAME flow_zaqbq1
              INCLUDES tests/gen tests/refshim)

  # Assembled quark-gluon vertex flow, structures {1,4,7}, vs the FormTracer oracles, graded
  # ANGLE-INTEGRATED (a loop-routing difference is odd and cancels in the integral, so only the
  # integrated value is physical). Supersedes the never-wired pointwise compare_aqbq147.cpp.
  nt_add_test(compare_aqbq147_int tests/refshim/compare_aqbq147_int.cpp NAME flow_aqbq147_int
              INCLUDES tests/gen tests/refshim)

  # Symbolic dressing collection: collected Zq (DressingCollection -> True) vs the distributed Zq.
  nt_add_test(compare_zq_collect tests/refshim/compare_zq_collect.cpp NAME flow_zq_collect
              INCLUDES tests/gen tests/refshim)

  # NUMERIC (matrix-product) backend validation: ZA gluon self-energy vs the FORM oracle; ZA3 quark
  # triangle vs the FORM oracle (the headline — generates in seconds at <0.4 GB where the inv path OOMs).
  nt_add_test(compare_za_num tests/refshim/compare_za_num.cpp NAME flow_za_num
              INCLUDES tests/gen tests/refshim)

  nt_add_test(compare_za3_num tests/refshim/compare_za3_num.cpp NAME flow_za3_num
              INCLUDES tests/gen tests/refshim)

  # pure-YM ghost-gluon vertex: numeric vs the FORM oracle. Guards the disconnected-Lorentz-component
  # (product-not-sum) codegen bug — the only flow with such a diagram.
  nt_add_test(compare_zacbc_num tests/refshim/compare_zacbc_num.cpp NAME flow_zacbc_num
              INCLUDES tests/gen tests/refshim)

  # ZA3 with the FULL quark-gluon vertex {1,4,7} tensor basis (the dense struct-7 case). Gate for the
  # struct-7 codegen fix: with ZAqbq4=ZAqbq7=0 the 1/4/7 numeric kernel must reduce EXACTLY to the
  # FORM-validated struct-1 numeric kernel (ZA3_num_kernel), and differ from it with the real 4/7
  # dressings. (A full oracle is impractical at this size; the struct-1 kernel is the trusted reference.)
  nt_add_test(compare_za3_147_num tests/refshim/compare_za3_147_num.cpp NAME flow_za3_147_num
              INCLUDES tests/gen tests/refshim)

  # ZA3 1/4/7 numeric vs the copied FormTracer oracle (independent physical check of structures 4/7).
  nt_add_test(compare_za3_147_form tests/refshim/compare_za3_147_form.cpp NAME flow_za3_147_form
              INCLUDES tests/gen tests/refshim)

  # etaPiL pion anomalous dimension: numeric kernel vs the copied FormTracer oracle (independent
  # tensor-trace engines on the same pion two-point wave-function loop).
  nt_add_test(compare_etapil_form tests/refshim/compare_etapil_form.cpp NAME flow_etapil_form
              INCLUDES tests/gen tests/refshim)

  # ns/eval timing of the 1/4/7 numeric kernel vs the FORM oracle (build on demand: not a pass/fail
  # test). `cmake --build build --target bench_147 && ./build/bench_147` reproduces the README numbers.
  nt_add_exe(bench_147 tests/refshim/bench_147.cpp EXCLUDE_FROM_ALL INCLUDES tests/gen tests/refshim)

  # The other benchmark, wired the same way. EXCLUDE_FROM_ALL keeps it off the default build;
  # naming it here keeps it compiling (a source that is never built rots silently).
  nt_add_exe(bench_aqbq147 tests/refshim/bench_aqbq147.cpp EXCLUDE_FROM_ALL
             INCLUDES tests/gen tests/refshim)

  nt_add_test(compare_za4_num tests/refshim/compare_za4_num.cpp NAME flow_za4_num
              INCLUDES tests/gen tests/refshim)

  # Pure-GAUGE ZA4: the topologies compare_za4_num.cpp does NOT cover (it is the QCD quark box).
  # Grades the ZA3^4 box, ZA3^2.ZA4 triangle, ZA4^2 bubble and ghost box SEPARATELY by polynomial
  # subtraction — a full-strength compare is dominated by the box and hides the others.
  nt_add_test(compare_ym_za4_num tests/refshim/compare_ym_za4_num.cpp NAME flow_ym_za4_num
              INCLUDES tests/gen tests/refshim)

  # ZA4 (four-gluon box, quark loop) with the FULL {1,4,7} vertex — the heaviest 1/4/7 target, made
  # tractable by the σ^{μν} commutator fold (~14 min generation vs the multi-hour unfolded contraction).
  # The committed kernel is ~5.3 MB (tests/gen/ZA4_147_num_kernel{,s}.hh) and compiles heavily at -O3
  # (~13 s, ~0.4 GB), so this test is OFF by default rather than absent. Regenerate the kernel with
  #   wolfram -script tests/gen/gen_qcd_za4_147_numeric.wls
  # then configure -DNUMTRACER_BUILD_ZA4_147=ON (the EXISTS guard below also covers a pruned kernel).
  # Validation is by struct-reduction: with ZAqbq4=ZAqbq7=0 the 1/4/7 kernel must reduce to the
  # FORM-validated ZA4_num_kernel (measured max rel err 8.3e-12), and differ with the real 4/7 dressings.
  option(NUMTRACER_BUILD_ZA4_147 "Build the ZA4 1/4/7 struct-reduction test (heavy ~5.3MB committed kernel)" OFF)
  if(NUMTRACER_BUILD_ZA4_147 AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/gen/ZA4_147_num_kernel.hh")
    nt_add_test(compare_za4_147_num tests/refshim/compare_za4_147_num.cpp NAME flow_za4_147_num
                INCLUDES tests/gen tests/refshim)
  endif()

  nt_add_test(compare_zq_num tests/refshim/compare_zq_num.cpp NAME flow_zq_num
              INCLUDES tests/gen tests/refshim)

  # Per-flavour dressings: dressing the u-quark and d-quark DIFFERENTLY (broken flavour symmetry).
  # Two explicit flavour loops, each with its own runtime dressing (Gu/Gd, GuDot/GdDot) and NO
  # SU(Nf) flavour group; numeric kernel vs the FORM oracle + the per-flavour independence/breaking
  # checks (kernels generated by tests/gen/gen_flavour_split.wls).
  nt_add_test(compare_flavour_split tests/refshim/compare_flavour_split.cpp NAME flow_flavour_split
              INCLUDES tests/gen tests/refshim)

  # Per-component (group-diagonal) dressings: dress u/d differently WITHIN the SU(2) flavour group
  # (no per-flavour diagram split). Validated by exact equivalence to flow_flavour_split (the
  # separate-diagram kernel), so no external oracle is needed (kernels by gen/gen_flavour_ingroup.wls).
  nt_add_test(compare_flavour_ingroup tests/refshim/compare_flavour_ingroup.cpp
              NAME flow_flavour_ingroup INCLUDES tests/gen tests/refshim)

  # A FUNDAMENTAL flavour index with NO flavour generators anywhere (a kaon-like doublet). The only
  # flow whose flavour deltas form a WEB the blind contraction cannot close, so the only one that
  # exercises promoteFlavResidue handing the residue to the SU(N) engine. Validated by exact
  # equivalence between the plain deltaFundFlav spelling and the Sqrt[2 Nf] TFlav[0,..] spelling of
  # the same object, so no external oracle is needed (kernels by gen/gen_kaon_tadpole.wls).
  nt_add_test(compare_kaon_tadpole tests/refshim/compare_kaon_tadpole.cpp NAME flow_kaon_tadpole
              INCLUDES tests/gen tests/refshim)

  # Per-component ADJOINT dressing (gluon condensation): an SU(3)-adjoint line dressed component-by-
  # component (Z_A^a, 8 components) folded through the group. Validated by the collapse property
  # (all components equal == the colour-blind kernel) + per-component breaking — no external oracle
  # needed (kernels by gen/gen_gluon_condensate.wls).
  nt_add_test(compare_gluon_condensate tests/refshim/compare_gluon_condensate.cpp
              NAME flow_gluon_condensate INCLUDES tests/gen tests/refshim)

  # FunKit's colour-split quark propagator: per-colour blocks deltaFundCol[A1, c] deltaFundCol[c, A2]
  # with a FIXED integer c become per-colour projectors (ntSUNDiagFund), never a colour sum. Graded
  # against the same flow spelled with ntSUNDiagFund by hand, the FORM oracle, and (flavour analogue)
  # flow_flavour_split (kernels by gen/gen_pinned_fund.wls and gen/gen_pinned_fund_form.wls).
  nt_add_test(compare_pinned_fund tests/refshim/compare_pinned_fund.cpp
              NAME flow_pinned_fund INCLUDES tests/gen tests/refshim)

  # Longitudinal-projector codegen gate: numeric backend vs a direct analytic oracle for a hand-built
  # net mixing ntLongProj + ntTransProj (kernel generated by tests/gen/gen_proj_numeric.wls).
  nt_add_test(compare_proj_num tests/compare_proj_num.cpp NAME proj_num INCLUDES tests/gen)

  # Multi-term (Plus) Dirac projector codegen gate: numeric backend vs a direct analytic oracle for a
  # hand-built net whose projector is an EAGER Plus of MIXED gamma parity (branches with 0 and 1 γ),
  # kernel generated by tests/gen/gen_multiterm_proj_numeric.wls. The regression guard for the
  # odd-trace filter in DSL.m: judging parity on the DIAGRAM-GLOBAL γ count discarded the whole
  # diagram (global count 3 → odd) along with its non-vanishing even branch, silently emitting an
  # identically-zero kernel. The verdict must be per-branch — drop only when EVERY branch is odd.
  nt_add_test(compare_multiterm_proj_num tests/compare_multiterm_proj_num.cpp NAME multiterm_proj_num
              INCLUDES tests/gen)

  # Four-quark Fierz orthonormality on a REAL basis (FierzCompleteNf2Nc3NJL), kernel from
  # tests/gen/gen_fierz_ortho_numeric.wls. The only gate with TWO independent spinor lines, and the
  # only one exercising the SU(N) Levi-Civita contraction (colour AND flavour) on physics input --
  # including an epsilon pair straddling an eager Plus in the diquark vertex.
  nt_add_test(compare_fierz_ortho tests/compare_fierz_ortho.cpp NAME fierz_ortho INCLUDES tests/gen)

  # Fixed-Lorentz-component gate (gamma^0 & co, the finite-T 3+1 split the four-quark Fierz bases are
  # written in), kernels from tests/gen/gen_fixedcomp_numeric.wls. A fixed component is an index
  # pinned to a CONCRETE value; the DSL had no such notion, so the literal 0 was read as a
  # contraction label and checkLabels aborted with privclash. NumTrace now rewrites it into a
  # contraction with the constant unit basis vector e_i (an ordinary slash), so this gate also pins
  # 0-based component indexing and equivalence with the explicit-unit-vector formulation.
  nt_add_test(compare_fixedcomp_num tests/compare_fixedcomp_num.cpp NAME fixedcomp_num INCLUDES tests/gen)

  # Projector-orthonormality gate: <P_i,V_j> = delta_ij over a whole tensor basis, contracted against
  # a distinct-prime weight matrix so one scalar covers all n^2 pairs (kernel generated by
  # tests/gen/gen_ortho_numeric.wls). The real-physics counterpart of the hand-built gates: the
  # multi-term-projector bug made <P_7,T_7> trace to an identically-zero kernel, which shows up here
  # as a deficit of exactly that pair's weight.
  nt_add_test(compare_ortho_num tests/compare_ortho_num.cpp NAME ortho_num INCLUDES tests/gen)

  # Finite-temperature codegen gate: numeric backend vs a direct analytic oracle for a hand-built
  # finite-T net exercising ntElectricProj/ntMagneticProj/ntTransProj + ntSPS + ntVec[q,0] over
  # propFrameFT (kernel generated by tests/gen/gen_ftproj_numeric.wls).
  nt_add_test(compare_ftproj_num tests/compare_ftproj_num.cpp NAME ftproj_num INCLUDES tests/gen)

  # Finite-T ELECTRIC/MAGNETIC VERTEX SPLIT gate (kernels from tests/gen/gen_emvertex_numeric.wls).
  # Where ftproj_num puts one electric and one magnetic projector on the SAME momentum, this puts
  # three projectors on three DIFFERENT external momenta through a shared three-index core — the
  # structure arXiv:1708.03482 App. B puts under the gluonic vertices. It checks the two identities
  # the paper's (D1) projection rests on: <V[MMM],V[EEM]> = 0 and Pi^M + Pi^E = Pi_perp summing back
  # up. Both are zero statements, so a deliberately non-zero control kernel sets the scale they are
  # graded against. The independence is in the second identity: its two sides are lowered through
  # different leaves (transverse, 1/q^2 atoms, against electric+magnetic, 1/|q_vec|^2) and must
  # still agree exactly.
  nt_add_test(compare_emvertex_num tests/compare_emvertex_num.cpp NAME emvertex_num INCLUDES tests/gen)

  # Finite-T SPATIAL VECTOR gate (kernels from tests/gen/gen_spatialvec_numeric.wls): FormTracer's
  # `vecs[q,mu]` acronym and the spatial pslash `vecs[q,mu] gamma[mu,d1,d2]`, which NumTracer routes
  # through the ntSpatialVec momentum leaf (frame components with the temporal slot zeroed) so that a
  # spatial slash is emitted as an ordinary slash. Where ftproj_num covers the SCALAR spatial product
  # ntSPS, this covers the spatial VECTOR: barred and unbarred legs interleaved in one Dirac trace, a
  # composite spatial momentum (the linearity push), and a zero identity tying the ntSPS scalar path
  # to the ntSpatialVec engine path — the two must agree.
  nt_add_test(compare_spatialvec_num tests/compare_spatialvec_num.cpp NAME spatialvec_num
              INCLUDES tests/gen)

  # Disconnected Dirac x Lorentz codegen gate: numeric backend vs a direct analytic oracle for a
  # hand-built net whose diagrams factorize into a closed Dirac trace, a constant colour trace, and an
  # index-disjoint pure-Lorentz scalar that MULTIPLY (kernel generated by tests/gen/gen_discdirac_numeric.wls).
  # The regression guard for MakeNTKernel::disconnectmix (the hSigL sigma-quark vertex): the numeric
  # backend factors the disconnected Lorentz scalar as its own trace and multiplies it in.
  nt_add_test(compare_discdirac_num tests/compare_discdirac_num.cpp NAME discdirac_num INCLUDES tests/gen)

  # COMPLEX x MULTI-TRACE codegen gate (kernel generated by tests/gen/gen_cplxdisc_numeric.wls).
  # Every multi-trace flow above is REAL, so MakeNTKernel emits one body for it and neither real
  # projection is built; every complex flow is LINEAR in its trace tokens. This fixture is the
  # intersection, and it is where ntRePartIntegrand's linear decomposition breaks: it leaks its
  # Unique["tr$"] placeholders into the C++ and double-counts every multilinear term.
  # TWO sources on purpose: the three bodies live behind `#if <FLOW>_VERDICT` in one header, so the
  # oracle TU compiles it a second time with the verdict forced to 0 to instantiate the untouched
  # complex body. See the comment at the top of compare_cplxdisc_num.cpp.
  nt_add_test(compare_cplxdisc_num tests/compare_cplxdisc_num.cpp tests/compare_cplxdisc_num_oracle.cpp
              NAME cplxdisc_num INCLUDES tests/gen)

  # SINGLE-PRECISION codegen gate: the cplxdisc flow emitted with "ComputeType" -> "float", graded
  # against the double complex body. -Wdouble-promotion -Werror on the float TU turns any double left
  # in the emitted kernel into a build failure.
  nt_add_test(compare_cplxdisc_float tests/compare_cplxdisc_float.cpp tests/compare_cplxdisc_num_oracle.cpp
              NAME cplxdisc_float INCLUDES tests/gen)
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    set_source_files_properties(tests/compare_cplxdisc_float.cpp
      PROPERTIES COMPILE_OPTIONS "-Wdouble-promotion;-Werror=double-promotion")
  endif()

  # FINITE-DENSITY codegen gate (kernels generated by tests/gen/gen_cplxrt_numeric.wls).
  # Every other complex fixture carries its `I` as a bare multiplicative factor, which the re/imaginary
  # split reads off directly. This one puts a Complex under a NEGATIVE POWER — the shape a finite-mu
  # quark propagator has, 1/(l0 + I*muq + Ep)^2 — where that split is not merely slow but silently
  # WRONG: Coefficient power-series expands a rational function and returns the leading term, deleting
  # muq from the denominator. "ComplexRuntimeProjection" defers that one projection to runtime instead.
  # THREE sources: the bodies live behind `#if <FLOW>_VERDICT` in one header, so the oracle TU compiles
  # it again with the verdict forced to 0 (untouched complex body = the correct-by-construction
  # oracle), and a third TU compiles the "RealOutput" -> True twin, which drops that complex body
  # altogether. This flow probes verdict 0, so it is also the only gate on what RealOutput does there.
  nt_add_test(compare_cplxrt_num tests/compare_cplxrt_num.cpp tests/compare_cplxrt_num_oracle.cpp
                                 tests/compare_cplxrt_num_realoutput.cpp
                                 tests/compare_cplxrt_num_endproj.cpp
              NAME cplxrt_num INCLUDES tests/gen)
  # The RealOutput kernel deliberately carries a #warning for the verdict-0 truncation, and that TU
  # exists precisely to compile it. Silence it there only, so an intentional warning does not read as
  # a defect — and so -Werror builds are still possible. The two compilers spell it differently and
  # each REJECTS the other's spelling with a note, so this has to be keyed on the compiler id rather
  # than passing both.
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    set_source_files_properties(tests/compare_cplxrt_num_realoutput.cpp
      PROPERTIES COMPILE_OPTIONS "-Wno-#warnings")
  elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set_source_files_properties(tests/compare_cplxrt_num_realoutput.cpp
      PROPERTIES COMPILE_OPTIONS "-Wno-cpp")
  endif()

  # COMPLEX-FRAME codegen gate (kernels generated by tests/gen/gen_cplxenv_numeric.wls). A quark leg at
  # finite density has frequency p0 - i muq, so an internal projector denominator 1/k^2 and a dressing
  # atom become complex; each rides a (Re, Im) pair of real env slots. Graded against a direct
  # std::complex evaluation; also pins a complex numeric coefficient inside a Lorentz sum.
  nt_add_test(compare_cplxenv_num tests/compare_cplxenv_num.cpp NAME cplxenv_num INCLUDES tests/gen)

  # Spinor line closed on ONE head (the chiral condensate tr S): splitSelfTraces must close a repeated
  # spinor label with the Dirac delta (kernels generated by tests/gen/gen_selftrace_numeric.wls).
  nt_add_test(compare_selftrace_num tests/compare_selftrace_num.cpp NAME selftrace_num INCLUDES tests/gen)

  # A squared tensor sum contracted with itself (DSL.m splitSquaredSums), as a projector equal to the vertex
  # tensor it projects on gives it (kernels generated by tests/gen/gen_sqsum_numeric.wls).
  nt_add_test(compare_sqsum_num tests/compare_sqsum_num.cpp NAME sqsum_num INCLUDES tests/gen)

  # The SU(N) symmetric tensor ntSUNd through codegen (kernels generated by tests/gen/gen_dsym_numeric.wls):
  # emission, a colour Plus, a generator trace and a component-sensitive diag-dressed fold.
  nt_add_test(compare_dsym_num tests/compare_dsym_num.cpp NAME dsym_num INCLUDES tests/gen)

  # Trace FUSION of diag-dressed diagrams (kernels generated by tests/gen/gen_diagfuse_numeric.wls):
  # diagrams sharing a dressing coefficient and a colour token fuse into one trace, and a constant
  # token folds into the coefficient. Each fused kernel is graded against an explicit-scalar twin.
  nt_add_test(compare_diagfuse_num tests/compare_diagfuse_num.cpp NAME diagfuse_num INCLUDES tests/gen)

  # ZERO TRACES (kernel generated by tests/gen/gen_zero_trace_numeric.wls): a trace that contracts to zero returns
  # nt_zero_t, and the term it multiplies folds away at compile time. The kernel must equal the closed form, also
  # with a NaN in the dressing that only multiplies the zero trace.
  nt_add_test(compare_zero_trace_num tests/compare_zero_trace_num.cpp NAME zero_trace_num INCLUDES tests/gen)

  # SYMMETRY REDUCTION (kernels generated by tests/gen/gen_symmred_numeric.wls): a loop summed over its leg
  # permutations, traced in full and with "SymmetryReduction". Both must have the same average over the rotations
  # that map the external momenta onto each other.
  nt_add_test(compare_symmred_num tests/compare_symmred_num.cpp NAME symmred_num INCLUDES tests/gen)

  # σL δ-closed meson-loop regression: a quark line threading two pion γ5 vertices closed by a BARE
  # spinor δ external projector (the σL scalar component) — tr(δ·γ5·S·γ5·S) ∝ l1·p1. Guards the
  # orderDiracFacs undirected-walk fix: the old directed walk collapsed this δ-closed loop to a single
  # γ5 → tr(γ5)=0. Numeric (gamma-trace theorem) vs a direct analytic oracle for the closed-form trace
  # (l1·p1)·G(l1²)·G(p²), which is non-vanishing (kernel generated by tests/gen/gen_sigl_dirac.wls).
  # tests/refshim for nt_regulators.hpp (the kernel calls RF unqualified), not for the shim.
  nt_add_test(compare_sigl_dirac tests/refshim/compare_sigl_dirac.cpp NAME flow_sigl_dirac
              INCLUDES tests/gen tests/refshim)

  # Finite-temperature quark self-energy (hand-coded, dependency-free): the numeric engine contracts
  # the closed Dirac trace tr[(γ·p) γ^μ (γ·q) γ^ν] against the finite-T gluon line
  # ZAE·P_E(l) + ZAM·P_M(l) in the heat-bath frame (p0 = πT), checked against the closed-form trace
  # identity oracle.
  nt_add_test(test_finiteT_quark tests/test_finiteT_quark.cpp NAME finiteT_quark)

  # ---- Wolfram UNIT tests (fast, not opt-in) ---------------------------------------------------
  # Pure symbolic checks over mathematica/ that need no generation, no C++ and no compile, so they
  # run in a PLAIN ctest in about a second — unlike codegen_regen below, which is the only other
  # thing that can see a change to mathematica/ and which takes minutes behind an opt-in flag (so in
  # practice it is not run while editing). Registered only if a Wolfram kernel exists; otherwise the
  # suite silently keeps its previous coverage rather than failing on a missing dependency.
  find_program(NT_WOLFRAM_EXE NAMES wolfram wolframscript math)
  if(NT_WOLFRAM_EXE)
    # -pacletreadonly: 2 s after startup the kernel may start an asynchronous paclet-index download, and
    # exiting while it runs segfaults (libcurl is unloaded under its own thread), after all checks passed.
    set(NT_WOLFRAM_SCRIPT "${NT_WOLFRAM_EXE}" -noprompt -pacletreadonly -script)

    # Real/imaginary projection of a complex integrand: the ntImagSplitSafeQ shape table (a
    # silently-wrong-kernel guard), byte-identity of the one-pass ntRePartLinear against the
    # per-token-Coefficient formulation it replaced, and the multilinear route's exactness.
    add_test(NAME wolfram_complex_projection
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_complex_projection.wls")
    set_tests_properties(wolfram_complex_projection PROPERTIES LABELS wolfram TIMEOUT 300)

    # Fundamental-flavour contraction: contractFlavour's symmetry (a Kronecker delta is symmetric,
    # but the rules were head-to-tail only) and promoteFlavResidue, which hands whatever the blind
    # rules cannot close to the SU(N) engine. The design check is that the promotion is a strict
    # no-op when the flavour lines already close — that is what keeps the committed quark flows
    # byte-identical, and it is exactly what flow_kaon_tadpole (behind NT_RUN_CODEGEN) cannot see.
    add_test(NAME wolfram_flavour_contract
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_flavour_contract.wls")
    set_tests_properties(wolfram_flavour_contract PROPERTIES LABELS wolfram TIMEOUT 300)

    # Fixed (integer) colour/flavour indices in FromFunKit: per-colour blocks become projectors
    # (ntSUNDiagFund), Cartan generators diagonal deltas, checked by value; an input without fixed
    # indices is returned unchanged; what has no faithful mapping aborts.
    add_test(NAME wolfram_pinned_fund
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_pinned_fund.wls")
    set_tests_properties(wolfram_pinned_fund PROPERTIES LABELS wolfram TIMEOUT 300)

    # Colour zero-pruning: ntSingleGeneratorLoopQ (tr T^a = 0 on a closed fundamental loop with one
    # generator) and its use in compileColourSum. The negatives pin that it never fires on a nonzero
    # colour factor, in particular not on a loop through a dressed diagonal delta.
    add_test(NAME wolfram_colour_zero_prune
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_colour_zero_prune.wls")
    set_tests_properties(wolfram_colour_zero_prune PROPERTIES LABELS wolfram TIMEOUT 300)

    # k-only lookup hoisting: ntPatchHoistWrappers must patch DiFfRG's CT_get.cc for ANY coordinate
    # list (none, p0, p0 p, ...) and abort on a wrapper it cannot recognise; an unpatched wrapper only
    # fails much later, when the model is compiled.
    add_test(NAME wolfram_hoist_wrappers
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_hoist_wrappers.wls")
    set_tests_properties(wolfram_hoist_wrappers PROPERTIES LABELS wolfram TIMEOUT 300)

    # Spinor-loop ORIENTATION. A closed loop is emitted as a left-to-right 4x4 matrix product, and
    # orderDiracFacs recovers its order by walking the loop UNDIRECTED — so the walk always closes
    # and the pre-existing "loop did not close" guard cannot see an INCONSISTENT arrow structure
    # (two IN slots meeting, as at an anomalous qq / q-bar-q-bar diquark vertex). That loop needs a
    # transposed segment, which the product cannot express, so it would emit a silently WRONG
    # number; every other check is blind to it because spinor labels carry no orientation. Pins
    # both directions: a MIXED loop must abort, and a UNIFORMLY reversed one must NOT — the sigL /
    # etaPiL meson closures traverse every factor backwards (the walk seeds on a symmetric
    # ntDeltaDirac whose label order is arbitrary), which is harmless because reversing a closed
    # gamma loop is worth (-1)^(#gamma) and odd-gamma traces already vanish. A guard keyed on
    # direction instead of on mixture would turn every meson flow red.
    add_test(NAME wolfram_orientation_guard
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_orientation_guard.wls")
    set_tests_properties(wolfram_orientation_guard PROPERTIES LABELS wolfram TIMEOUT 300)

    # Momenta equal as frame vectors (l1 - p1 and l1 + p2 + p3 at p1 + p2 + p3 = 0) share one spelling, so
    # one env Base and Inv slot (canonicalizeEqualMomenta).
    add_test(NAME wolfram_equal_momenta
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_equal_momenta.wls")
    set_tests_properties(wolfram_equal_momenta PROPERTIES LABELS wolfram TIMEOUT 300)

    # Momenta along opposite directions (the legs q and -q) share the symbols of the direction, so that their
    # scalar products cancel (unitLoopMixedFrameSpec).
    add_test(NAME wolfram_opposite_directions
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_opposite_directions.wls")
    set_tests_properties(wolfram_opposite_directions PROPERTIES LABELS wolfram TIMEOUT 300)

    # The option "SymmetryReduction": which diagrams a rotation of the loop momentum merges, and which not (a
    # leg-dependent dressing, another tensor, a slightly different coefficient, an undeclared symbol).
    add_test(NAME wolfram_symmetry_reduction
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_symmetry_reduction.wls")
    set_tests_properties(wolfram_symmetry_reduction PROPERTIES LABELS wolfram TIMEOUT 300)

    # The proof behind DiFfRG's phi_even trait (ntPhiEvenQ): the frame reflection, no pseudotensors or fixed axes in
    # the diagrams, phi only in Cos and even powers of Sin in the scalar body.
    add_test(NAME wolfram_phi_even
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_phi_even.wls")
    set_tests_properties(wolfram_phi_even PROPERTIES LABELS wolfram TIMEOUT 300)

    # Collected Dirac slots: diracSlotDecompose must be an exact re-grouping of the vertex sum
    # (expanding the slot back gives the sum), and the collection gate must turn a dressed k=1 and
    # k=2 vertex into an ntDiracSlot under vertex collection.
    add_test(NAME wolfram_diracslot_roundtrip
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/gen/test_diracslot_roundtrip.wls")
    set_tests_properties(wolfram_diracslot_roundtrip PROPERTIES LABELS wolfram TIMEOUT 300)

    # A propagator numerator is split over its tensor structure only: the finite-T psdash γ sum
    # becomes separate slash options, a composite scalar dressing stays one coefficient.
    add_test(NAME wolfram_dressednum_expand
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/gen/test_dressednum_expand.wls")
    set_tests_properties(wolfram_dressednum_expand PROPERTIES LABELS wolfram TIMEOUT 300)

    # The C++ TYPE of each runtime kernel parameter: an AD-flagged scalar must be emitted
    # `const auto&` (an abbreviated template, the only thing that binds autodiff::real) and not
    # `const double&`. The ParameterOrder rework lost that to a With[] that closed one line early,
    # and NOTHING else in this repo can see it: generation succeeds, net counts are unchanged, the
    # kernels are numerically identical and the ordinary get() compiles — only the consumer's
    # AD_get.cc fails. "ADParams" is also reachable only through MakeNTKernelDiFfRG, which no test
    # calls, and no committed kernel under tests/gen contains `const auto&`, so even codegen_regen
    # is blind to this by construction. This is the only gate that observes the property.
    add_test(NAME wolfram_ad_param_typing
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_ad_param_typing.wls")
    set_tests_properties(wolfram_ad_param_typing PROPERTIES LABELS wolfram TIMEOUT 300)

    # The codegen EMISSION GUARDS: that $ntCppLeakPatterns still names symbols that exist (the list
    # had already gone stale once — it carried a deleted function's name, so the backstop was
    # watching for something unproducible), that ntExportCpp actually ABORTS on each pattern with
    # verbosity OFF (the scan lives inside an ntLog[] argument, so this also pins that ntLog keeps
    # evaluating its arguments), and that ntStageResult refuses a stage record with an unassigned
    # field — the structural counter to the outer-declare/inner-assign bug class in mkGenerateKernel.
    add_test(NAME wolfram_codegen_stages
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_codegen_stages.wls")
    set_tests_properties(wolfram_codegen_stages PROPERTIES LABELS wolfram TIMEOUT 300)

    # The guard against an emission killed from outside (OOM killer, wall-time limit), which runs no cleanup: the
    # order of the final kernel/manifest writes and, if DiFfRG's Mathematica package is installed, that the
    # MakeNTKernelDiFfRG scaffold's kernel_impl.hh carries an #error and an earlier manifest is gone while the
    # kernel is traced.
    add_test(NAME wolfram_emission_guard
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_emission_guard.wls")
    set_tests_properties(wolfram_emission_guard PROPERTIES LABELS wolfram TIMEOUT 300)

    # The "TraceTables" option (ntTraceTableOption, including "Precision") and the table form of a trace.
    add_test(NAME wolfram_trace_tables
             COMMAND ${NT_WOLFRAM_SCRIPT} "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_trace_tables.wls")
    set_tests_properties(wolfram_trace_tables PROPERTIES LABELS wolfram TIMEOUT 300)
  else()
    message(STATUS "NumTracer: no Wolfram kernel found; the fast mathematica/ unit tests are skipped")
  endif()

  # ---- CODEGEN test (opt-in) -------------------------------------------------------------------
  # Every test above runs a C++ binary against the PRE-GENERATED headers in tests/gen; Wolfram is
  # never invoked, so none of them can see a change to mathematica/. This one closes that gap: it
  # regenerates the kernels from source, rebuilds, and re-runs the flow tests. It needs Wolfram and
  # takes minutes, hence opt-in:
  #
  #     cmake -B build -DNUMTRACER_TEST_CODEGEN=ON
  #     NT_RUN_CODEGEN=1 ctest --test-dir build -L codegen
  #
  # It carries the label `codegen` and re-invokes ctest with `-LE codegen`, so it cannot recurse into
  # itself; for the same reason the install-time run below excludes the label.
  #
  # NT_RUN_CODEGEN is what makes it opt-in AT RUN TIME, and it is load-bearing. Registering the test
  # unconditionally put a tens-of-minutes Wolfram regeneration into a plain `ctest`, so the ordinary
  # suite went from ~50 s to intractable and was persistently red for stale-oracle reasons unrelated
  # to whatever was being tested. Without the variable the script exits SKIP_RETURN_CODE, so a plain
  # run reports it `Skipped` in 0 s — visibly not-run rather than silently absent, which matters
  # because this is the only test that can see a change to mathematica/.
  # (CTEST_CUSTOM_TESTS_IGNORE was tried first and is wrong: it also hides the test from
  # `ctest -L codegen`, making it unrunnable. CONFIGURATIONS does not exclude it from a plain run
  # on a single-config generator.)
  option(NUMTRACER_TEST_CODEGEN
         "Add a ctest that regenerates the kernels via Wolfram and re-runs the flow tests (slow)" OFF)
  if(NUMTRACER_TEST_CODEGEN)
    if(NOT NT_WOLFRAM_EXE)
      message(WARNING "NUMTRACER_TEST_CODEGEN=ON but no Wolfram kernel found; skipping the codegen test")
    else()
      add_test(NAME codegen_regen
               COMMAND "bash" "${CMAKE_CURRENT_SOURCE_DIR}/tests/gen/regen_check.sh" --ctest
               WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
      set_tests_properties(codegen_regen PROPERTIES
        LABELS codegen
        RUN_SERIAL TRUE          # regenerates in the source tree and rebuilds: must not race
        SKIP_RETURN_CODE 77      # exit 77 == "not requested"; see NT_RUN_CODEGEN above
        TIMEOUT 5400)
      set_property(TEST codegen_regen PROPERTY ENVIRONMENT "NT_BUILD_DIR=${CMAKE_BINARY_DIR}")
    endif()
  endif()

  # Run the test suite as part of `cmake --install` (and `make/ninja install`, which build
  # `all` first so the test binaries exist). A failing test aborts the install with a fatal
  # error. Off-switch: -DNUMTRACER_TEST_ON_INSTALL=OFF. Tests run against the build-tree
  # binaries, so this verifies the build we are about to install, independent of the prefix.
  option(NUMTRACER_TEST_ON_INSTALL "Run ctest as part of the install target" ON)
  if(NUMTRACER_TEST_ON_INSTALL)
    install(CODE "
      message(STATUS \"NumTracer: running the test suite before finishing install\")
      execute_process(
        COMMAND \"${CMAKE_CTEST_COMMAND}\" --test-dir \"${CMAKE_BINARY_DIR}\"
                --output-on-failure --build-config \"\$<CONFIG>\" -LE codegen
        RESULT_VARIABLE _nt_ctest_rc)
      if(NOT _nt_ctest_rc EQUAL 0)
        message(FATAL_ERROR \"NumTracer: tests failed (ctest exit \${_nt_ctest_rc}); install aborted\")
      endif()")
  endif()
endif()

# ##############################################################################
# GPU integration tests (CUDA + GSL; OFF by default so the core stays dependency-free)
# ##############################################################################
#
# Full 4D loop integrals of the generated ZA3/ZA4 kernels over a grid of external momenta,
# DiFfRG-style two-phase map/reduce on the GPU (tests/gpu/integrator.cuh — an internal test
# tool, not part of the shipped public headers).
# Needs the __host__ __device__ kernel variants (tests/gen/ZA{3,4}_gpu_kernel*.hh, regenerate
# with tests/gen/gen_qcd_za{3,4}_gpu.wls), the CUDA toolkit and GSL (quadrature nodes/weights).
# Configure with -DNUMTRACER_GPU_TESTS=ON; if the default host compiler is too new for nvcc,
# add -DCMAKE_CUDA_HOST_COMPILER=g++-14. clang CUDA also works (-DCMAKE_CUDA_COMPILER=clang++).
# Verified 2026-07-23 (CUDA 12.9, GSL 2.8, sm_89) with the default CXX at GCC 16, which nvcc rejects:
#   cmake -S numtracer -B build -DNUMTRACER_GPU_TESTS=ON -DNUMTRACER_KOKKOS_TESTS=ON \
#         -DCMAKE_CUDA_HOST_COMPILER=g++-14
# (CMAKE_CUDA_ARCHITECTURES defaults to `native` below, so it needs no flag.)
option(NUMTRACER_GPU_TESTS "Build the CUDA GPU loop-integral integration tests" OFF)
# Same tests expressed in Kokkos (CUDA backend) instead of raw CUDA + cub, for a framework
# overhead comparison. Uses the DiFfRG-bundled Kokkos install (override NT_KOKKOS_ROOT).
option(NUMTRACER_KOKKOS_TESTS "Build the Kokkos twins of the GPU integration tests" OFF)

if(NUMTRACER_GPU_TESTS OR NUMTRACER_KOKKOS_TESTS)
  find_package(GSL REQUIRED)
  # CPU same-quadrature reference (the committed HOST kernels), shared by the CUDA and Kokkos
  # test mains and always compiled as plain C++ by the configured CXX compiler.
  add_library(nt_gpu_ref STATIC tests/gpu/ref_za3.cpp tests/gpu/ref_za4.cpp)
  # tests/gpu BEFORE tests/gen: the generated kernels' `#include "shim.hpp"` must resolve to
  # the host/device shim, not tests/refshim's host-only one (which is not on this path at all).
  target_include_directories(nt_gpu_ref PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/tests/gpu
                                               ${CMAKE_CURRENT_SOURCE_DIR}/tests/gen)
  target_link_libraries(nt_gpu_ref PUBLIC NumTracer::NumTracer GSL::gsl)
endif()

if(NUMTRACER_GPU_TESTS)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES native)
  endif()
  enable_language(CUDA)
  set(CMAKE_CUDA_STANDARD 20)
  set(CMAKE_CUDA_STANDARD_REQUIRED ON)

  function(nt_gpu_test name)
    add_executable(${name} ${ARGN})
    target_link_libraries(${name} PRIVATE nt_gpu_ref)
    target_compile_options(${name} PRIVATE
      # --expt-relaxed-constexpr lets __device__ code call the constexpr host functions that read
      # the typed-out SU(3) tables (a permission, not a budget). No raised constexpr op/step limits
      # are needed: the SU(N) folding happens in the build-time generator, so the emitted kernel
      # only does table lookups — verified to compile at default limits (nvcc + gcc host pass).
      "$<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<CUDA_COMPILER_ID:NVIDIA>>:--expt-relaxed-constexpr;-O3;-lineinfo>"
      "$<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<CUDA_COMPILER_ID:Clang>>:-O3>")
    add_test(NAME ${name} COMMAND ${name})
    set_tests_properties(${name} PROPERTIES LABELS gpu)
  endfunction()

  nt_gpu_test(integrate_za3_gpu tests/gpu/integrate_za3_gpu.cu)
  nt_gpu_test(integrate_za4_gpu tests/gpu/integrate_za4_gpu.cu)
endif()

if(NUMTRACER_KOKKOS_TESTS)
  set(NT_KOKKOS_ROOT "$ENV{HOME}/.local/share/DiFfRG/bundled" CACHE PATH
      "Kokkos install prefix (default: the DiFfRG bundled install)")
  find_package(Kokkos REQUIRED PATHS ${NT_KOKKOS_ROOT} NO_DEFAULT_PATH)

  function(nt_kokkos_test name src)
    add_executable(${name} ${src})
    target_link_libraries(${name} PRIVATE nt_gpu_ref Kokkos::kokkos)
    # Kokkos::kokkos injects --expt-relaxed-constexpr, --extended-lambda and the arch flags; the
    # emitted kernel only reads the typed-out SU(3) tables, so no raised constexpr budget is needed.
    # route this target's C++ compiles through kokkos_launch_compiler -> nvcc_wrapper(g++-14)
    kokkos_compilation(TARGET ${name})
    add_test(NAME ${name} COMMAND ${name})
    set_tests_properties(${name} PROPERTIES LABELS "gpu;kokkos")
  endfunction()

  nt_kokkos_test(integrate_za3_kokkos tests/gpu/integrate_za3_kokkos.cpp)
  nt_kokkos_test(integrate_za4_kokkos tests/gpu/integrate_za4_kokkos.cpp)
endif()

# ##############################################################################
# Documentation
# ##############################################################################
#
# A Sphinx site bundling the C++ API (Doxygen wrapped by doxysphinx) and the
# narrative pages. It is orchestrated by documentation/build.sh, which needs
# Doxygen plus a Python 3.9–3.12 environment with the packages in
# documentation/requirements.txt. OFF by default so an ordinary build never
# needs the docs toolchain; we also degrade gracefully when it is missing.
option(NumTracer_DOCUMENTATION "Build the documentation site" OFF)

if(NumTracer_DOCUMENTATION)
  find_package(Doxygen)
  find_program(SPHINX_BUILD_EXECUTABLE sphinx-build)
  find_program(DOXYSPHINX_EXECUTABLE doxysphinx)

  if(DOXYGEN_FOUND AND SPHINX_BUILD_EXECUTABLE AND DOXYSPHINX_EXECUTABLE)
    message(STATUS "Documentation target configured (Doxygen + doxysphinx + Sphinx)")
    add_custom_target(
      documentation
      COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/documentation/build.sh
              ${CMAKE_CURRENT_BINARY_DIR}/documentation
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/documentation
      COMMENT "Building NumTracer documentation (C++ API + narrative)"
      VERBATIM)
  else()
    # Report exactly which tools are missing so the user knows what to supply.
    set(_doc_missing "")
    if(NOT DOXYGEN_FOUND)
      list(APPEND _doc_missing "doxygen")
    endif()
    if(NOT SPHINX_BUILD_EXECUTABLE)
      list(APPEND _doc_missing "sphinx-build")
    endif()
    if(NOT DOXYSPHINX_EXECUTABLE)
      list(APPEND _doc_missing "doxysphinx")
    endif()
    string(REPLACE ";" ", " _doc_missing_str "${_doc_missing}")
    message(WARNING
      "The 'documentation' target was NOT created: missing ${_doc_missing_str}.\n"
      "  * doxygen — install via your package manager (e.g. 'pacman -S doxygen').\n"
      "  * sphinx-build / doxysphinx — come from the Python toolchain. doxysphinx requires\n"
      "    Python 3.9-3.12 (NOT 3.13+), so create such an environment and install the deps:\n"
      "        python3.12 -m venv ${CMAKE_CURRENT_SOURCE_DIR}/documentation/.venv-docs\n"
      "        source ${CMAKE_CURRENT_SOURCE_DIR}/documentation/.venv-docs/bin/activate\n"
      "        pip install -r ${CMAKE_CURRENT_SOURCE_DIR}/documentation/requirements.txt\n"
      "    then re-run cmake with that environment ACTIVE so the tools are on PATH.\n"
      "  Or skip cmake entirely and build the docs directly:\n"
      "        bash ${CMAKE_CURRENT_SOURCE_DIR}/documentation/build.sh\n"
      "  Configure with -DNumTracer_DOCUMENTATION=OFF to silence this warning.")
  endif()
endif()
