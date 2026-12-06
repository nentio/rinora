//! Raster images as BMP data URLs, and the colour maps used for screen maps.

use std::f64::consts::PI;

/// Encodes a `width × height` image as a 24-bit BMP data URL. `rows` lists the
/// pixels row by row, starting with the bottom row.
pub fn bmp_data_url(width: usize, height: usize, rows: &[[u8; 3]]) -> String {
    assert_eq!(
        rows.len(),
        width * height,
        "pixel count does not match size"
    );
    let stride = (3 * width).div_ceil(4) * 4;
    let image_size = stride * height;
    let mut bytes = Vec::with_capacity(54 + image_size);
    bytes.extend_from_slice(b"BM");
    bytes.extend_from_slice(&(54 + image_size as u32).to_le_bytes());
    bytes.extend_from_slice(&[0; 4]);
    bytes.extend_from_slice(&54u32.to_le_bytes());
    bytes.extend_from_slice(&40u32.to_le_bytes());
    bytes.extend_from_slice(&(width as i32).to_le_bytes());
    bytes.extend_from_slice(&(height as i32).to_le_bytes()); // positive: bottom row first
    bytes.extend_from_slice(&1u16.to_le_bytes());
    bytes.extend_from_slice(&24u16.to_le_bytes());
    bytes.extend_from_slice(&[0; 4]); // no compression
    bytes.extend_from_slice(&(image_size as u32).to_le_bytes());
    bytes.extend_from_slice(&[0; 16]); // resolution and palette: unused
    for row in rows.chunks(width) {
        for &[r, g, b] in row {
            bytes.extend_from_slice(&[b, g, r]);
        }
        bytes.resize(bytes.len() + stride - 3 * width, 0);
    }
    format!("data:image/bmp;base64,{}", base64(&bytes))
}

fn base64(bytes: &[u8]) -> String {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let n = chunk
            .iter()
            .enumerate()
            .fold(0u32, |n, (i, &b)| n | (b as u32) << (16 - 8 * i));
        for i in 0..4 {
            out.push(if i <= chunk.len() {
                ALPHABET[(n >> (18 - 6 * i) & 63) as usize] as char
            } else {
                '='
            });
        }
    }
    out
}

/// Sequential map from black through purple and orange to pale yellow, for `t ∈ [0, 1]`.
pub fn intensity_color(t: f64) -> [u8; 3] {
    const STOPS: [[f64; 3]; 5] = [
        [0.0, 0.0, 4.0],
        [87.0, 16.0, 110.0],
        [188.0, 55.0, 84.0],
        [249.0, 142.0, 9.0],
        [252.0, 255.0, 164.0],
    ];
    let s = t.clamp(0.0, 1.0) * (STOPS.len() - 1) as f64;
    let i = (s.floor() as usize).min(STOPS.len() - 2);
    let f = s - i as f64;
    let mix = |c: usize| (STOPS[i][c] + f * (STOPS[i + 1][c] - STOPS[i][c])).round() as u8;
    [mix(0), mix(1), mix(2)]
}

/// Cyclic hue wheel for a phase in radians: red at 0, through yellow, green, cyan,
/// blue and magenta, back to red at 2π.
pub fn phase_color(phase: f64) -> [u8; 3] {
    let h = (phase.rem_euclid(2.0 * PI) / (2.0 * PI)) * 6.0;
    let x = 1.0 - (h % 2.0 - 1.0).abs();
    let (r, g, b) = match h as u32 {
        0 => (1.0, x, 0.0),
        1 => (x, 1.0, 0.0),
        2 => (0.0, 1.0, x),
        3 => (0.0, x, 1.0),
        4 => (x, 0.0, 1.0),
        _ => (1.0, 0.0, x),
    };
    let byte = |v: f64| (40.0 + 200.0 * v).round() as u8;
    [byte(r), byte(g), byte(b)]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn base64_matches_rfc4648_examples() {
        assert_eq!(base64(b""), "");
        assert_eq!(base64(b"f"), "Zg==");
        assert_eq!(base64(b"fo"), "Zm8=");
        assert_eq!(base64(b"foo"), "Zm9v");
        assert_eq!(base64(b"foobar"), "Zm9vYmFy");
    }

    #[test]
    fn bmp_rows_are_padded_to_four_bytes() {
        let url = bmp_data_url(1, 2, &[[1, 2, 3], [4, 5, 6]]);
        // 54-byte header + 2 rows × 4 bytes = 62 bytes = 84 base64 characters.
        assert_eq!(url.len(), "data:image/bmp;base64,".len() + 84);
    }

    #[test]
    fn colour_maps_cover_their_range() {
        assert_eq!(intensity_color(0.0), [0, 0, 4]);
        assert_eq!(intensity_color(1.0), [252, 255, 164]);
        assert_eq!(intensity_color(7.0), [252, 255, 164]);
        assert_eq!(phase_color(0.0), phase_color(2.0 * PI));
        assert_eq!(phase_color(0.0), [240, 40, 40]);
    }
}
