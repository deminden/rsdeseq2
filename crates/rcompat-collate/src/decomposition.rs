//! Unicode decompositions and combining classes, at the version R's collation
//! was observed with.

mod data;

const HANGUL_FIRST: u32 = 0xAC00;
const HANGUL_LAST: u32 = 0xD7A3;

/// Pass the full canonical decomposition of `c`, or `c` itself, to `emit`.
/// Combining marks are not reordered.
pub(crate) fn canonical(c: char, mut emit: impl FnMut(char)) {
    match lookup(&data::CANONICAL, c) {
        Some(parts) => parts.iter().copied().for_each(emit),
        None if (HANGUL_FIRST..=HANGUL_LAST).contains(&u32::from(c)) => hangul(c, emit),
        None => emit(c),
    }
}

/// Pass the full compatibility decomposition of `c`, or `c` itself, to `emit`.
pub(crate) fn compatible(c: char, emit: impl FnMut(char)) {
    match lookup(&data::COMPATIBLE, c) {
        Some(parts) => parts.iter().copied().for_each(emit),
        None => canonical(c, emit),
    }
}

/// The canonical combining class of `c`, 0 for characters that do not combine.
pub(crate) fn combining_class(c: char) -> u8 {
    let code = u32::from(c);
    let after = data::CLASSES.partition_point(|run| run.0 <= code);
    match after.checked_sub(1).map(|i| data::CLASSES[i]) {
        Some((first, length, class)) if code < first + u32::from(length) => class,
        _ => 0,
    }
}

/// Sort each run of combining marks by combining class (stable).
pub(crate) fn canonical_order(chars: &mut [char]) {
    for run in chars.split_mut(|&c| combining_class(c) == 0) {
        run.sort_by_key(|&c| combining_class(c));
    }
}

fn lookup(table: &'static [(u32, u16)], c: char) -> Option<&'static [char]> {
    if c.is_ascii() {
        return None;
    }
    let code = u32::from(c);
    let (key, start) = table[table.binary_search_by_key(&code, |e| e.0 >> 5).ok()?];
    let start = usize::from(start);
    Some(&data::POOL[start..start + (key & 31) as usize])
}

/// A Hangul syllable decomposes by arithmetic into two or three jamo.
fn hangul(c: char, emit: impl FnMut(char)) {
    let index = u32::from(c) - HANGUL_FIRST;
    let trailing = index % 28;
    [
        Some(0x1100 + index / 588),
        Some(0x1161 + index % 588 / 28),
        (trailing > 0).then_some(0x11A7 + trailing),
    ]
    .into_iter()
    .flatten()
    .filter_map(char::from_u32)
    .for_each(emit);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// FNV-1a over the class and both decompositions of every code point.
    /// `scripts/provenance/build_decomposition_table.py --check` compares them
    /// with unicode-normalization 0.1.25; this keeps them there.
    #[test]
    fn every_code_point_keeps_its_decomposition() {
        let mut hash = 0xCBF2_9CE4_8422_2325_u64;
        let mut add = |value: u32| {
            hash = (hash ^ u64::from(value)).wrapping_mul(0x0100_0000_01B3);
        };
        for c in (0..=0x10_FFFF).filter_map(char::from_u32) {
            add(u32::from(combining_class(c)));
            canonical(c, |x| add(u32::from(x)));
            add(u32::MAX);
            compatible(c, |x| add(u32::from(x)));
            add(u32::MAX);
        }
        assert_eq!(hash, 0x8C8C_2852_26AC_4D73, "{hash:#018X}");
    }

    #[test]
    fn marks_are_sorted_within_their_run() {
        let mut text = ['a', '\u{301}', '\u{325}', 'b', '\u{301}', '\u{300}'];
        canonical_order(&mut text);
        assert_eq!(text, ['a', '\u{325}', '\u{301}', 'b', '\u{301}', '\u{300}']);
    }
}
