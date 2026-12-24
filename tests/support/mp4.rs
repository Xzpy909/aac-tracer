//! Reads the AAC packets of simple MP4 files. It is only here for the tests and the examples.

use std::ops::Range;

/// The settings and packets of the first AAC track, or nothing if the file is not as expected.
pub fn read(file: &[u8]) -> Option<(Vec<u8>, Vec<&[u8]>)> {
    let movie = find(file, b"moov")?;
    let table = boxes(movie).filter(|b| b.0 == *b"trak").find_map(|(_, track)| {
        let table =
            [b"mdia", b"minf", b"stbl"].into_iter().try_fold(track, |b, name| find(b, name));
        table.filter(|table| find(table, b"stsd").is_some_and(|s| s.get(12..16) == Some(b"mp4a")))
    })?;
    let config = read_config(find(table, b"stsd")?.get(8 + 36..)?)?;

    let sizes = find(table, b"stsz")?;
    let same = number(sizes, 4)?;
    let count = number(sizes, 8)?;
    let chunks = match find(table, b"stco") {
        Some(list) => (0..number(list, 4)?).map(|i| number(list, 8 + 4 * i)).collect(),
        None => {
            let list = find(table, b"co64")?;
            (0..number(list, 4)?).map(|i| number(list, 12 + 8 * i)).collect::<Option<Vec<_>>>()
        }
    }?;
    let runs = find(table, b"stsc")?;
    let mut packets = Vec::new();
    for run in 0..number(runs, 4)? {
        let first = number(runs, 8 + 12 * run)?.checked_sub(1)?;
        let per_chunk = number(runs, 12 + 12 * run)?;
        let end = match run + 1 < number(runs, 4)? {
            true => number(runs, 20 + 12 * run)?.checked_sub(1)?,
            false => chunks.len(),
        };
        for &chunk in chunks.get(first..end)? {
            let mut position = chunk;
            for _ in 0..per_chunk.min(count - packets.len()) {
                let size = if same > 0 { same } else { number(sizes, 12 + 4 * packets.len())? };
                packets.push(file.get(position..position + size)?);
                position += size;
            }
        }
    }
    Some((config, packets))
}

/// Finds the settings in the descriptors of an `esds` box, which can be in a `wave` box.
fn read_config(entry: &[u8]) -> Option<Vec<u8>> {
    let start = entry.windows(4).position(|name| name == b"esds")? + 8;
    let mut data = entry.get(start..)?;
    loop {
        let (&tag, rest) = data.split_first()?;
        let length = rest.iter().position(|byte| byte & 0x80 == 0)? + 1;
        let size = rest[..length].iter().fold(0, |size, b| size << 7 | usize::from(b & 0x7f));
        let rest = &rest[length..];
        data = match tag {
            3 => rest.get(3..)?,
            4 => rest.get(13..)?,
            5 => return rest.get(..size).map(<[u8]>::to_vec),
            _ => return None,
        };
    }
}

fn boxes(data: &[u8]) -> impl Iterator<Item = ([u8; 4], &[u8])> {
    let mut position = 0;
    std::iter::from_fn(move || {
        let mut content: Range<usize> = position + 8..position + number(data, position)?;
        let name = data.get(position + 4..position + 8)?.try_into().ok()?;
        match content.end - position {
            0 => content.end = data.len(),
            1 => content = position + 16..position + number(data, position + 12)?,
            _ => {}
        }
        position = content.end;
        Some((name, data.get(content)?))
    })
}

fn find<'a>(data: &'a [u8], name: &[u8; 4]) -> Option<&'a [u8]> {
    boxes(data).find(|b| b.0 == *name).map(|b| b.1)
}

fn number(data: &[u8], position: usize) -> Option<usize> {
    let bytes = data.get(position..position + 4)?;
    Some(u32::from_be_bytes(bytes.try_into().ok()?) as usize)
}
