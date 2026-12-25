/* tslint:disable */
/* eslint-disable */

export class WasmCluckSolver {
    free(): void;
    [Symbol.dispose](): void;
    backend_info(): string;
    static benchmark_gds_bytes(name: string): Uint8Array;
    export_csv(): string;
    export_touchstone(format: string): string;
    filament_geometry_f32(): Float32Array;
    load_benchmark(name: string, substrate_um: number, quality: string, f_max_hz: number): string;
    load_gds(label: string, bytes: Uint8Array | number[], top_cell: string | null | undefined, substrate_um: number, quality: string, max_cell_um: number, f_max_hz: number): string;
    load_greens_lut(bytes: Uint8Array | number[]): string;
    constructor();
    panel_geometry_f32(): Float32Array;
    set_homogeneous(eps_r: number): void;
    solve_sweep_json(f_start_hz: number, f_stop_hz: number, points: number, log_spaced: boolean, z0_ohm: number, touchstone_format: string, on_progress?: Function | null): string;
}

export type InitInput = RequestInfo | URL | Response | BufferSource | WebAssembly.Module;

export interface InitOutput {
    readonly memory: WebAssembly.Memory;
    readonly __wbg_wasmclucksolver_free: (a: number, b: number) => void;
    readonly wasmclucksolver_backend_info: (a: number) => [number, number];
    readonly wasmclucksolver_benchmark_gds_bytes: (a: number, b: number) => [number, number, number, number];
    readonly wasmclucksolver_export_csv: (a: number) => [number, number, number, number];
    readonly wasmclucksolver_export_touchstone: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wasmclucksolver_filament_geometry_f32: (a: number) => [number, number];
    readonly wasmclucksolver_load_benchmark: (a: number, b: number, c: number, d: number, e: number, f: number, g: number) => [number, number, number, number];
    readonly wasmclucksolver_load_gds: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number, j: number, k: number, l: number) => [number, number, number, number];
    readonly wasmclucksolver_load_greens_lut: (a: number, b: number, c: number) => [number, number, number, number];
    readonly wasmclucksolver_new: () => number;
    readonly wasmclucksolver_panel_geometry_f32: (a: number) => [number, number];
    readonly wasmclucksolver_set_homogeneous: (a: number, b: number) => [number, number];
    readonly wasmclucksolver_solve_sweep_json: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number, i: number) => [number, number, number, number];
    readonly __wbindgen_exn_store: (a: number) => void;
    readonly __externref_table_alloc: () => number;
    readonly __wbindgen_externrefs: WebAssembly.Table;
    readonly __wbindgen_free: (a: number, b: number, c: number) => void;
    readonly __wbindgen_malloc: (a: number, b: number) => number;
    readonly __wbindgen_realloc: (a: number, b: number, c: number, d: number) => number;
    readonly __externref_table_dealloc: (a: number) => void;
    readonly __wbindgen_start: () => void;
}

export type SyncInitInput = BufferSource | WebAssembly.Module;

/**
 * Instantiates the given `module`, which can either be bytes or
 * a precompiled `WebAssembly.Module`.
 *
 * @param {{ module: SyncInitInput }} module - Passing `SyncInitInput` directly is deprecated.
 *
 * @returns {InitOutput}
 */
export function initSync(module: { module: SyncInitInput } | SyncInitInput): InitOutput;

/**
 * If `module_or_path` is {RequestInfo} or {URL}, makes a request and
 * for everything else, calls `WebAssembly.instantiate` directly.
 *
 * @param {{ module_or_path: InitInput | Promise<InitInput> }} module_or_path - Passing `InitInput` directly is deprecated.
 *
 * @returns {Promise<InitOutput>}
 */
export default function __wbg_init (module_or_path?: { module_or_path: InitInput | Promise<InitInput> } | InitInput | Promise<InitInput>): Promise<InitOutput>;
