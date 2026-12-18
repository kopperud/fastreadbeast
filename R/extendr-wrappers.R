# Hand-written wrappers for the Rust functions (see src/rust/src/lib.rs)
fb_parse_string <- function(text, max_trees) .Call(wrap__fb_parse_string, text, max_trees)
fb_parse_file   <- function(path, max_trees) .Call(wrap__fb_parse_file, path, max_trees)
