//! Single-pass parser for NEXUS / Newick trees with BEAST-style `[&key=value,...]`
//! annotations. No dependency on R, so it can be unit-tested with plain `cargo test`.
//!
//! Node numbering follows `ape`: tips are `1..=ntip` in order of appearance, internal
//! nodes are `ntip+1..` in order of the opening parenthesis (root = `ntip+1`), and
//! edges are listed in cladewise (pre-)order.

use std::collections::HashMap;

pub type Result<T> = std::result::Result<T, String>;

#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Num(f64),
    Set(Vec<f64>),
    Str(String),
}

#[derive(Debug, Clone, PartialEq)]
pub enum Column {
    /// one value per node (tips first), `NaN` for missing
    Num(Vec<f64>),
    /// one numeric vector per node, empty for missing
    Set(Vec<Vec<f64>>),
    /// one string per node, `None` for missing
    Str(Vec<Option<String>>),
}

#[derive(Debug)]
pub struct ParsedTree {
    pub name: String,
    pub ntip: usize,
    pub nnode: usize,
    /// (parent, child), 1-based `ape` ids, cladewise order
    pub edge: Vec<(i32, i32)>,
    /// `NaN` where no branch length was given
    pub edge_length: Vec<f64>,
    pub tip_label: Vec<String>,
    /// internal-node labels (e.g. posterior support written as a bare number)
    pub node_label: Vec<String>,
    pub root_length: f64,
    /// byte offset of each node's first annotation in the input (`NaN` if none), ape id order
    pub ann_pos: Vec<f64>,
    /// the raw Newick text this tree was parsed from
    pub treetext: String,
    /// annotation columns, each of length `ntip + nnode`
    pub annotations: Vec<(String, Column)>,
}

struct Node {
    parent: u32,
    is_tip: bool,
    label: Option<String>,
    length: f64,
    /// byte ranges of `[...]` comments attached to this node
    ann: Vec<(usize, usize)>,
}

const NO_PARENT: u32 = u32::MAX;

/// NEXUS translate table: tip ids -> names, in file order (defines tip numbering)
pub struct Translate {
    pub index: HashMap<String, usize>,
    pub names: Vec<String>,
}


#[inline]
fn is_delim(b: u8) -> bool {
    matches!(b, b',' | b'(' | b')' | b':' | b';' | b'[') || b.is_ascii_whitespace()
}

/// Parse one Newick string (optionally preceded by `[&R]` / `[&U]`).
pub fn parse_newick(
    input: &str,
    translate: Option<&Translate>,
    name: &str,
) -> Result<ParsedTree> {
    let s = input.as_bytes();
    let n = s.len();
    let mut nodes: Vec<Node> = Vec::with_capacity(n / 20 + 4);
    let mut stack: Vec<u32> = Vec::new();
    let mut cur: Option<u32> = None;
    let mut i = 0usize;
    let mut finished = false;

    macro_rules! new_node {
        ($is_tip:expr) => {{
            let parent = stack.last().copied().unwrap_or(NO_PARENT);
            nodes.push(Node {
                parent,
                is_tip: $is_tip,
                label: None,
                length: f64::NAN,
                ann: Vec::new(),
            });
            (nodes.len() - 1) as u32
        }};
    }

    while i < n {
        let b = s[i];
        match b {
            _ if b.is_ascii_whitespace() => i += 1,
            b'(' => {
                let id = new_node!(false);
                stack.push(id);
                cur = None;
                i += 1;
            }
            b',' => {
                cur = None;
                i += 1;
            }
            b')' => {
                cur = Some(stack.pop().ok_or("unbalanced ')'")?);
                i += 1;
            }
            b';' => {
                finished = true;
                break;
            }
            b'[' => {
                let start = i;
                let mut depth = 0usize;
                while i < n {
                    match s[i] {
                        b'[' => depth += 1,
                        b']' => {
                            depth -= 1;
                            if depth == 0 {
                                break;
                            }
                        }
                        _ => {}
                    }
                    i += 1;
                }
                if i >= n {
                    return Err("unterminated '[' comment".into());
                }
                i += 1; // past ']'
                if let Some(c) = cur {
                    nodes[c as usize].ann.push((start, i));
                }
            }
            b':' => {
                i += 1;
                while i < n && s[i].is_ascii_whitespace() {
                    i += 1;
                }
                let start = i;
                while i < n && !is_delim(s[i]) {
                    i += 1;
                }
                let txt = &input[start..i];
                let len: f64 = txt
                    .parse()
                    .map_err(|_| format!("bad branch length '{}'", txt))?;
                let c = match cur {
                    Some(c) => c,
                    None => {
                        // unnamed tip, e.g. "(:1,:2)"
                        let id = new_node!(true);
                        cur = Some(id);
                        id
                    }
                };
                nodes[c as usize].length = len;
            }
            _ => {
                // a label
                let label = if b == b'\'' {
                    i += 1;
                    let mut out = String::new();
                    let mut seg = i;
                    loop {
                        if i >= n {
                            return Err("unterminated quoted label".into());
                        }
                        if s[i] == b'\'' {
                            out.push_str(&input[seg..i]);
                            if i + 1 < n && s[i + 1] == b'\'' {
                                out.push('\'');
                                i += 2;
                                seg = i;
                                continue;
                            }
                            i += 1;
                            break;
                        }
                        i += 1;
                    }
                    out
                } else {
                    let start = i;
                    while i < n && !is_delim(s[i]) {
                        i += 1;
                    }
                    input[start..i].to_string()
                };
                match cur {
                    Some(c) if !nodes[c as usize].is_tip && nodes[c as usize].label.is_none() => {
                        nodes[c as usize].label = Some(label);
                    }
                    None => {
                        let id = new_node!(true);
                        nodes[id as usize].label = Some(label);
                        cur = Some(id);
                    }
                    Some(_) => return Err(format!("unexpected label '{}'", label)),
                }
            }
        }
    }
    if !finished && !stack.is_empty() {
        return Err("unbalanced '(' (missing ')' or ';')".into());
    }
    if nodes.is_empty() {
        return Err("no tree found".into());
    }

    // ---- ape numbering ---------------------------------------------------
    let ntip = nodes.iter().filter(|x| x.is_tip).count();
    let nnode = nodes.len() - ntip;
    let mut ape_id = vec![0i32; nodes.len()];
    // With a translate table, tip i is the i-th entry (consistent across trees, like
    // ape::read.nexus / treeio). Otherwise: order of appearance (like ape::read.tree).
    let use_translate = translate.map_or(false, |tr| {
        tr.names.len() == ntip
            && nodes.iter().filter(|x| x.is_tip).all(|x| {
                x.label.as_ref().map_or(false, |l| tr.index.contains_key(l))
            })
    });
    let (mut t, mut k) = (0i32, ntip as i32);
    for (idx, nd) in nodes.iter().enumerate() {
        if nd.is_tip {
            t += 1;
            ape_id[idx] = if use_translate {
                translate.unwrap().index[nd.label.as_ref().unwrap()] as i32 + 1
            } else {
                t
            };
        } else {
            k += 1;
            ape_id[idx] = k;
        }
    }
    if use_translate {
        let mut seen = vec![false; ntip];
        for (idx, nd) in nodes.iter().enumerate() {
            if nd.is_tip {
                let id = ape_id[idx] as usize - 1;
                if seen[id] {
                    return Err("duplicate tip in tree".into());
                }
                seen[id] = true;
            }
        }
    }

    let mut edge = Vec::with_capacity(nodes.len());
    let mut edge_length = Vec::with_capacity(nodes.len());
    let mut root_length = f64::NAN;
    for (idx, nd) in nodes.iter().enumerate() {
        if nd.parent == NO_PARENT {
            root_length = nd.length;
        } else {
            edge.push((ape_id[nd.parent as usize], ape_id[idx]));
            edge_length.push(nd.length);
        }
    }

    let mut tip_label = vec![String::new(); ntip];
    let mut node_label = vec![String::new(); nnode];
    for (idx, nd) in nodes.iter().enumerate() {
        let id = ape_id[idx] as usize;
        if nd.is_tip {
            let l = nd.label.clone().unwrap_or_default();
            tip_label[id - 1] = match translate {
                Some(tr) if use_translate => tr.names[id - 1].clone(),
                Some(tr) => tr.index.get(&l).map_or(l, |&j| tr.names[j].clone()),
                None => l,
            };
        } else if let Some(l) = &nd.label {
            node_label[id - ntip - 1] = l.clone();
        }
    }

    // ---- annotations -----------------------------------------------------
    let mut col_index: HashMap<&str, usize> = HashMap::new();
    let mut col_names: Vec<&str> = Vec::new();
    let mut cells: Vec<Vec<(usize, Value)>> = Vec::new(); // per column: (ape node idx0, value)
    for (idx, nd) in nodes.iter().enumerate() {
        let id0 = ape_id[idx] as usize - 1;
        for &(a, b) in &nd.ann {
            let body = &input[a + 1..b - 1];
            let body = match body.strip_prefix('&') {
                Some(x) => x,
                None => continue, // ordinary comment
            };
            for (key, val) in split_annotations(body) {
                let c = *col_index.entry(key).or_insert_with(|| {
                    col_names.push(key);
                    cells.push(Vec::new());
                    col_names.len() - 1
                });
                cells[c].push((id0, parse_value(val)));
            }
        }
    }
    let total = ntip + nnode;
    let mut ann_pos = vec![f64::NAN; total];
    for (idx, nd) in nodes.iter().enumerate() {
        if let Some(&(a, _)) = nd.ann.iter().find(|&&(a, b)| input[a..b].starts_with("[&")) {
            ann_pos[ape_id[idx] as usize - 1] = a as f64;
        }
    }
    let annotations = col_names
        .iter()
        .zip(cells)
        .map(|(name, cs)| (name.to_string(), build_column(cs, total)))
        .collect();

    Ok(ParsedTree {
        name: name.to_string(),
        ntip,
        nnode,
        edge,
        edge_length,
        tip_label,
        node_label,
        root_length,
        ann_pos,
        treetext: input.trim().to_string(),
        annotations,
    })
}

/// Split `a=1,b={1,2},c="x,y"` at top-level commas into (key, value) pairs.
fn split_annotations(body: &str) -> Vec<(&str, &str)> {
    let bytes = body.as_bytes();
    let mut out = Vec::new();
    let (mut depth, mut in_quote, mut start) = (0i32, false, 0usize);
    for (i, &b) in bytes.iter().enumerate() {
        match b {
            b'"' => in_quote = !in_quote,
            b'{' if !in_quote => depth += 1,
            b'}' if !in_quote => depth -= 1,
            b',' if !in_quote && depth == 0 => {
                push_pair(&body[start..i], &mut out);
                start = i + 1;
            }
            _ => {}
        }
    }
    push_pair(&body[start..], &mut out);
    out
}

fn push_pair<'a>(item: &'a str, out: &mut Vec<(&'a str, &'a str)>) {
    if let Some(eq) = item.find('=') {
        let key = item[..eq].trim();
        if !key.is_empty() {
            out.push((key, item[eq + 1..].trim()));
        }
    }
}

fn parse_value(v: &str) -> Value {
    if let Some(inner) = v.strip_prefix('{').and_then(|x| x.strip_suffix('}')) {
        let nums: Option<Vec<f64>> = inner
            .split(',')
            .map(|x| x.trim().parse::<f64>().ok())
            .collect();
        return match nums {
            Some(n) => Value::Set(n),
            None => Value::Str(v.to_string()),
        };
    }
    if let Ok(x) = v.parse::<f64>() {
        return Value::Num(x);
    }
    Value::Str(v.trim_matches('"').to_string())
}

fn value_to_string(v: &Value) -> String {
    match v {
        Value::Num(x) => x.to_string(),
        Value::Set(xs) => format!(
            "{{{}}}",
            xs.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")
        ),
        Value::Str(s) => s.clone(),
    }
}

fn build_column(cells: Vec<(usize, Value)>, total: usize) -> Column {
    let all_num = cells.iter().all(|(_, v)| matches!(v, Value::Num(_)));
    let all_numeric = cells
        .iter()
        .all(|(_, v)| matches!(v, Value::Num(_) | Value::Set(_)));
    if all_num {
        let mut col = vec![f64::NAN; total];
        for (i, v) in cells {
            if let Value::Num(x) = v {
                col[i] = x;
            }
        }
        Column::Num(col)
    } else if all_numeric {
        let mut col = vec![Vec::new(); total];
        for (i, v) in cells {
            col[i] = match v {
                Value::Num(x) => vec![x],
                Value::Set(xs) => xs,
                Value::Str(_) => unreachable!(),
            };
        }
        Column::Set(col)
    } else {
        let mut col = vec![None; total];
        for (i, v) in cells {
            col[i] = Some(value_to_string(&v));
        }
        Column::Str(col)
    }
}

// ---- NEXUS handling -----------------------------------------------------------

/// Parse a file's text: either a bare Newick string, or a NEXUS file with an optional
/// `Translate` block and one or more `tree NAME = ...;` statements.
pub fn parse_text(text: &str, max_trees: Option<usize>) -> Result<Vec<ParsedTree>> {
    let trimmed = text.trim_start();
    let is_nexus = trimmed.len() >= 6 && trimmed[..6].eq_ignore_ascii_case("#nexus");
    if !is_nexus {
        return Ok(vec![parse_newick(trimmed, None, "")?]);
    }

    let lower = text.to_ascii_lowercase(); // same byte offsets as `text`
    let trees_start = lower.find("begin trees").ok_or("no 'begin trees' block")?;
    let block = &text[trees_start..];
    let block_lower = &lower[trees_start..];

    // translate table
    let mut translate: Option<Translate> = None;
    // only look for Translate before the first tree statement (tip names may contain the word)
    let first_tree = block_lower.find("\ntree ").unwrap_or(block_lower.len());
    if let Some(tp) = block_lower[..first_tree].find("translate") {
        let after = &block[tp + "translate".len()..];
        let end = after.find(';').ok_or("unterminated Translate block")?;
        let mut tr = Translate { index: HashMap::new(), names: Vec::new() };
        for entry in after[..end].split(',') {
            let entry = entry.trim();
            if entry.is_empty() {
                continue;
            }
            let (key, val) = entry
                .split_once(|c: char| c.is_whitespace())
                .ok_or_else(|| format!("bad Translate entry '{}'", entry))?;
            tr.index.insert(key.to_string(), tr.names.len());
            tr.names.push(unquote(val.trim()));
        }
        translate = Some(tr);
    }

    // tree statements: lines beginning with "tree" (case-insensitive)
    let mut out = Vec::new();
    let mut pos = 0usize;
    while pos < block.len() {
        let line_end = block[pos..].find('\n').map(|x| pos + x).unwrap_or(block.len());
        let line = block[pos..line_end].trim_start();
        if line.len() > 5
            && line[..4].eq_ignore_ascii_case("tree")
            && line.as_bytes()[4].is_ascii_whitespace()
        {
            let eq = line.find('=').ok_or("tree statement without '='")?;
            let name = line[4..eq].trim().trim_start_matches('*').trim();
            let tree = parse_newick(&line[eq + 1..], translate.as_ref(), name)?;
            out.push(tree);
            if max_trees.map_or(false, |m| out.len() >= m) {
                break;
            }
        }
        pos = line_end + 1;
    }
    if out.is_empty() {
        return Err("no 'tree' statements found".into());
    }
    Ok(out)
}

fn unquote(s: &str) -> String {
    if s.len() >= 2 && s.starts_with('\'') && s.ends_with('\'') {
        s[1..s.len() - 1].replace("''", "'")
    } else {
        s.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simple_tree() {
        let t = parse_newick("((A:1,B:2):3,C:4);", None, "").unwrap();
        assert_eq!(t.ntip, 3);
        assert_eq!(t.nnode, 2);
        assert_eq!(t.tip_label, vec!["A", "B", "C"]);
        // root = 4, inner = 5
        assert_eq!(t.edge, vec![(4, 5), (5, 1), (5, 2), (4, 3)]);
        assert_eq!(t.edge_length, vec![3.0, 1.0, 2.0, 4.0]);
    }

    #[test]
    fn beast_annotations() {
        let s = "[&R] ((1[&rate=0.5,h={0.1,0.3}]:1,2[&rate=0.7]:2)[&posterior=0.9]:3,3:4);";
        let names = ["Alpha", "Beta", "Gamma"];
        let tr = Translate {
            index: (1..=3).map(|i| (i.to_string(), i - 1)).collect(),
            names: names.iter().map(|x| x.to_string()).collect(),
        };
        let t = parse_newick(s, Some(&tr), "x").unwrap();
        assert_eq!(t.tip_label, vec!["Alpha", "Beta", "Gamma"]);
        let rate = t.annotations.iter().find(|(k, _)| k == "rate").unwrap();
        match &rate.1 {
            Column::Num(v) => {
                assert_eq!(v[0], 0.5);
                assert_eq!(v[1], 0.7);
                assert!(v[2].is_nan());
            }
            _ => panic!(),
        }
        let post = t.annotations.iter().find(|(k, _)| k == "posterior").unwrap();
        match &post.1 {
            Column::Num(v) => assert_eq!(v[4], 0.9), // inner node = id 5 -> idx 4
            _ => panic!(),
        }
        let h = t.annotations.iter().find(|(k, _)| k == "h").unwrap();
        match &h.1 {
            Column::Set(v) => assert_eq!(v[0], vec![0.1, 0.3]),
            _ => panic!(),
        }
    }

    #[test]
    fn quoted_and_node_labels() {
        let t = parse_newick("(('a b':1,'it''s':1)0.95:1,c:2);", None, "").unwrap();
        assert_eq!(t.tip_label, vec!["a b", "it's", "c"]);
        assert_eq!(t.node_label, vec!["", "0.95"]);
    }

    #[test]
    fn translate_order_defines_tip_numbers() {
        let s = "#NEXUS\nBegin trees;\n Translate\n 1 A,\n 2 B,\n 3 C\n ;\ntree t = ((3:1,1:1):1,2:2);\nEnd;\n";
        let t = &parse_text(s, None).unwrap()[0];
        assert_eq!(t.tip_label, vec!["A", "B", "C"]);
        // tip 3 (C) is first in the tree string
        assert_eq!(t.edge[1], (5, 3));
    }

    #[test]
    fn nexus_with_translate() {
        let s = "#NEXUS\nBegin trees;\n\tTranslate\n\t\t1 A,\n\t\t2 B\n\t\t;\ntree TREE1 = [&R] (1:1,2:1);\nEnd;\n";
        let v = parse_text(s, None).unwrap();
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].tip_label, vec!["A", "B"]);
        assert_eq!(v[0].name, "TREE1");
    }
}
