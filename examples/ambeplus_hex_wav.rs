//! 1 行 1 フレームの 16 進（AMBE+ 4000 RATET 26 のチャネルフレーム 128 ビット、MSB 先頭の 32 桁）を復号し、WAV（8kHz mono 16bit）と
//! フレームごとの訂正数を書く解析用。空行は失われたフレームとして扱う。
//! 使い方: ambeplus_hex_wav <入力.txt> <出力.wav>
fn write_wav(path: &str, pcm: &[i16]) {
    let mut b = Vec::with_capacity(44 + pcm.len() * 2);
    let data = (pcm.len() * 2) as u32;
    b.extend_from_slice(b"RIFF");
    b.extend_from_slice(&(36 + data).to_le_bytes());
    b.extend_from_slice(b"WAVEfmt ");
    for v in [16u32] {
        b.extend_from_slice(&v.to_le_bytes());
    }
    for v in [1u16, 1u16] {
        b.extend_from_slice(&v.to_le_bytes());
    }
    for v in [8000u32, 16000u32] {
        b.extend_from_slice(&v.to_le_bytes());
    }
    for v in [2u16, 16u16] {
        b.extend_from_slice(&v.to_le_bytes());
    }
    b.extend_from_slice(b"data");
    b.extend_from_slice(&data.to_le_bytes());
    for s in pcm {
        b.extend_from_slice(&s.to_le_bytes());
    }
    std::fs::write(path, b).expect("WAV を書く");
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 3 {
        eprintln!("usage: ambeplus_hex_wav <入力.txt> <出力.wav>");
        std::process::exit(2);
    }
    let text = std::fs::read_to_string(&a[1]).expect("入力");
    let mut dec = mbe::ambeplus::decoder::Decoder::default();
    let mut pcm = Vec::new();
    let mut corrected = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        let out = if line.is_empty() {
            dec.decode_lost()
        } else {
            let mut f = [0u8; 16];
            for (k, b) in f.iter_mut().enumerate() {
                *b = u8::from_str_radix(&line[2 * k..2 * k + 2], 16).expect("16 進");
            }
            dec.decode_bytes(&f)
        };
        corrected.push(out.fec.map(|f| f.corrected as i64).unwrap_or(-1));
        pcm.extend_from_slice(&out.pcm);
    }
    write_wav(&a[2], &pcm);
    let mut hist = std::collections::BTreeMap::new();
    for c in &corrected {
        *hist.entry(*c).or_insert(0usize) += 1;
    }
    eprintln!("frames {} corrected {:?}", corrected.len(), hist);
}
