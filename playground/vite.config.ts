// Relative paths, so the built page works at a site root or in a
// subdirectory of one, as GitHub Pages serves it; and a target recent
// enough for the top-level `await` that loads the module. A plain object
// rather than `defineConfig`, so the file needs nothing installed to be
// read.
export default { base: "./", build: { target: "es2022" } };
