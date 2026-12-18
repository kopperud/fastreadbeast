use extendr_api::prelude::*;
use extendr_api::Result;

mod parser;
use parser::{Column, ParsedTree};

fn col_to_robj(col: &Column) -> Robj {
    match col {
        Column::Num(v) => Doubles::from_values(v.iter().map(|&x| {
            if x.is_nan() {
                Rfloat::na()
            } else {
                Rfloat::from(x)
            }
        }))
        .into(),
        Column::Set(v) => List::from_values(v.iter().map(|xs| {
            if xs.is_empty() {
                Robj::from(())
            } else {
                Doubles::from_values(xs.iter().copied()).into()
            }
        }))
        .into(),
        Column::Str(v) => Strings::from_values(v.iter().map(|x| match x {
            Some(s) => Rstr::from(s.as_str()),
            None => Rstr::na(),
        }))
        .into(),
    }
}

fn tree_to_robj(t: &ParsedTree) -> Robj {
    let ne = t.edge.len();
    let mut edge = Vec::with_capacity(2 * ne);
    edge.extend(t.edge.iter().map(|e| e.0));
    edge.extend(t.edge.iter().map(|e| e.1));
    let mut edge_robj: Robj = Integers::from_values(edge).into();
    edge_robj.set_attrib("dim", [ne as i32, 2i32]).unwrap();

    let el = Doubles::from_values(t.edge_length.iter().map(|&x| {
        if x.is_nan() {
            Rfloat::na()
        } else {
            Rfloat::from(x)
        }
    }));

    let mut ann_names: Vec<String> = Vec::new();
    let mut ann_cols: Vec<Robj> = Vec::new();
    for (k, c) in &t.annotations {
        ann_names.push(k.clone());
        ann_cols.push(col_to_robj(c));
    }
    let mut ann = List::from_values(ann_cols);
    ann.set_names(ann_names).unwrap();

    let root_edge: Robj = if t.root_length.is_nan() {
        Robj::from(())
    } else {
        Robj::from(t.root_length)
    };
    let mut out = List::from_pairs(vec![
        ("edge", edge_robj),
        ("edge.length", el.into()),
        ("Nnode", Robj::from(t.nnode as i32)),
        (
            "tip.label",
            Strings::from_values(t.tip_label.iter().map(|s| s.as_str())).into(),
        ),
        (
            "node.label",
            Strings::from_values(t.node_label.iter().map(|s| s.as_str())).into(),
        ),
        ("root.edge", root_edge),
        ("name", Robj::from(t.name.as_str())),
        ("annotations", ann.into()),
        ("ann.pos", Doubles::from_values(t.ann_pos.iter().map(|&x| if x.is_nan() { Rfloat::na() } else { Rfloat::from(x) })).into()),
        ("treetext", Robj::from(t.treetext.as_str())),
    ]);
    out.set_class(["phylo"]).unwrap();
    out.into()
}

/// Parse trees from a NEXUS/Newick string. Returns a list of `phylo` objects.
/// @noRd
#[extendr]
fn fb_parse_string(text: &str, max_trees: i32) -> Result<List> {
    let max = if max_trees > 0 {
        Some(max_trees as usize)
    } else {
        None
    };
    let trees = parser::parse_text(text, max).map_err(|e| Error::Other(e))?;
    Ok(List::from_values(trees.iter().map(tree_to_robj)))
}

/// Parse trees from a file. @noRd
#[extendr]
fn fb_parse_file(path: &str, max_trees: i32) -> Result<List> {
    let text =
        std::fs::read_to_string(path).map_err(|e| Error::Other(format!("{}: {}", path, e)))?;
    fb_parse_string(&text, max_trees)
}

extendr_module! {
    mod fastreadbeast;
    fn fb_parse_string;
    fn fb_parse_file;
}
