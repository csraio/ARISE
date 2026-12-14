# Web client (loaded when working under public/)

Web client (plan "web client"): the `web` preset builds the engine for the page
(`apps/wasm`, release) into `build/web/apps/wasm/arise_engine.{js,wasm}`. Its functions take
plain JavaScript values and answer in JSON (`arise::pipeline`). The page's JavaScript lives in
`public/js/`; its tests (`public/tests/*.test.js`) use Node's built-in runner and load that
engine (or the module named by `ARISE_ENGINE_JS`):
    cmake --preset web && cmake --build --preset web       # after emsdk_env.sh
    "$EMSDK_NODE" --test public/tests/*.test.js
    python3 -m http.server --directory build/web/site 8000  # then open http://localhost:8000
The build also assembles the page and the engine in `build/web/site` (`arise_site`), which any
static web server can serve (ES modules do not load from `file://`). The `web` preset
(`ARISE_SITE_TABLE`) also writes the shipped 13C shift table into `site/data/carbon_shifts.arst`,
with the nmrshiftdb2 licence and NMRexp notice beside it: `tools/self_train_shifts.cpp`, compiled
to WebAssembly, runs under Node at build time (about a minute), and a Node test checks it is
byte-identical to the native build's table. The engine gets it as bytes (`readShiftTable`), never
by itself. `public/js/main.js` only
wires the page to the tested modules (engine, peaks, pubchem, groups, results, record); it has
no tests until browser tests are added.
`apps/wasm` builds only with Emscripten, so scripts/run_clang_tidy.sh skips it; CI's `web`
job compiles it with every warning as an error and runs the Node tests.
