#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUT_DIR="${1:-${ROOT_DIR}/docs/demo}"
mkdir -p "${OUT_DIR}"

em++ -std=c++20 -Os -flto -fno-rtti -fno-exceptions -Wall -Wextra -Werror \
  -sMALLOC=emmalloc \
  -DKRISITE_COORD_BITS=26 \
  -DKRISITE_FORCE_PORTABLE=1 \
  -I"${ROOT_DIR}/include" \
  "${ROOT_DIR}/demos/wasm/krisite_demo_wasm.cpp" \
  -o "${OUT_DIR}/krisite_demo.js" \
  -sWASM=1 \
  -sMODULARIZE=1 \
  -sEXPORT_NAME=createKrisiteDemo \
  -sALLOW_MEMORY_GROWTH=1 \
  -sINITIAL_MEMORY=33554432 \
  -sSTACK_SIZE=4194304 \
  -sENVIRONMENT=web,node \
  -sEXPORTED_RUNTIME_METHODS='["UTF8ToString","HEAPF32","HEAPU32","HEAP32","HEAPU8"]' \
  -sEXPORTED_FUNCTIONS='["_malloc","_free","_kri_demo_run_csg","_kri_demo_run_hull","_kri_demo_run_delaunay","_kri_demo_ddg_init","_kri_demo_ddg_query_multi_heat","_kri_demo_run_reconstruct","_kri_demo_run_tda","_kri_demo_run_deform","_kri_demo_run_cad","_kri_demo_csg_canvas_reset","_kri_demo_csg_canvas_brush","_kri_demo_csg_canvas_undo","_kri_demo_csg_canvas_emit","_kri_demo_csg_preview_tool","_kri_demo_csg_commit_tool","_kri_demo_arap_interactive_init","_kri_demo_arap_interactive_toggle_pin","_kri_demo_arap_interactive_drag","_kri_demo_sculpt_interactive_init","_kri_demo_sculpt_interactive_stroke","_kri_demo_sculpt_interactive_undo","_kri_demo_sculpt_interactive_finish","_kri_demo_sdf_probe","_kri_demo_vert_ptr","_kri_demo_vert_count","_kri_demo_norm_ptr","_kri_demo_color_ptr","_kri_demo_scalar_ptr","_kri_demo_index_ptr","_kri_demo_index_count","_kri_demo_point_ptr","_kri_demo_point_count","_kri_demo_wire_ptr","_kri_demo_wire_count","_kri_demo_ghost_vert_ptr","_kri_demo_ghost_norm_ptr","_kri_demo_ghost_vert_count","_kri_demo_ghost_wire_ptr","_kri_demo_ghost_wire_count","_kri_demo_run_codec","_kri_demo_codec_export","_kri_demo_export_ptr","_kri_demo_codec_import","_kri_demo_csg_canvas_redo","_kri_demo_arap_interactive_begin_drag","_kri_demo_arap_interactive_undo","_kri_demo_arap_interactive_redo","_kri_demo_sculpt_interactive_redo","_kri_demo_export_active","_kri_demo_send_active_to","_kri_demo_run_geolab","_kri_demo_stats_json"]'

ls -lh "${OUT_DIR}/krisite_demo.js" "${OUT_DIR}/krisite_demo.wasm"
