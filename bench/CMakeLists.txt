# Krisite — ベンチマーク（SPEC-phase0.md §9「side() のスループットを計測」）

add_executable(arith_bench arith_bench.cpp)
target_link_libraries(arith_bench PRIVATE krisite)
target_include_directories(arith_bench PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../tests)

add_executable(pred_bench pred_bench.cpp)
target_link_libraries(pred_bench PRIVATE krisite)
target_include_directories(pred_bench PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../tests)

# Krisite — スープ経路の計数と時間（SPEC-phase3.md §11）。
# **コーパスを使うので tests/ を include します**（ベンチも同じ配置で測るため）。
add_executable(soup_bench soup_bench.cpp)
target_link_libraries(soup_bench PRIVATE krisite)
target_include_directories(soup_bench PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../tests)

# Krisite — 段別の費用係数 c_b を合成入力で測る（PERF.md §1.1）。
# **コーパスは使いません**（葉の分布を独立に振る必要があるため、入力を自分で作ります）。
add_executable(stage_bench stage_bench.cpp)
target_link_libraries(stage_bench PRIVATE krisite)

# Phase 0-13 全機能総合ベンチマーク（v0.5.2）
add_executable(full_suite_bench full_suite_bench.cpp)
target_link_libraries(full_suite_bench PRIVATE krisite)
