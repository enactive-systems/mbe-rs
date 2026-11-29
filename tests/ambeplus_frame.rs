//! AMBE+ 4000 の欄とフレームの種類（`ambeplus::frame`）。
use mbe::ambeplus::frame::{self, Fields, Frame, ToneFields};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u32 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 16) as u32
    }
}

fn random_fields(rng: &mut Rng) -> Fields {
    Fields {
        b0: (rng.next() % 128) as u8,
        b1: (rng.next() % 64) as u8,
        b2: (rng.next() % 64) as u8,
        b3: (rng.next() % 512) as u16,
        b4: (rng.next() % 128) as u8,
        hoc: core::array::from_fn(|_| (rng.next() % 32) as u8),
        interp: (rng.next() % 4) as u8,
        l2_gain: (rng.next() % 8) as u8,
        l2_vq: (rng.next() % 128) as u8,
        l2x: core::array::from_fn(|_| (rng.next() % 16) as u8),
        l2x_bit: (rng.next() % 2) as u8,
    }
}

#[test]
fn fields_roundtrip() {
    let mut rng = Rng(7);
    for _ in 0..1000 {
        let f = random_fields(&mut rng);
        assert_eq!(Fields::from_bits(&f.to_bits()), f);
    }
    // 80 ビット → 欄 → 80 ビット
    for _ in 0..1000 {
        let s: [u8; 80] = core::array::from_fn(|_| (rng.next() & 1) as u8);
        assert_eq!(Fields::from_bits(&s).to_bits(), s);
    }
}

/// 欄が 80 ビットをちょうど 1 回ずつ使う（各欄を全 1 にしたときのビットの和集合が 80 で重ならない）。
#[test]
fn fields_cover_every_bit_once() {
    let full = Fields {
        b0: 0x7f,
        ..Default::default()
    };
    let parts = [
        full,
        Fields {
            b1: 0x3f,
            ..Default::default()
        },
        Fields {
            b2: 0x3f,
            ..Default::default()
        },
        Fields {
            b3: 0x1ff,
            ..Default::default()
        },
        Fields {
            b4: 0x7f,
            ..Default::default()
        },
        Fields {
            hoc: [0x1f; 4],
            ..Default::default()
        },
        Fields {
            interp: 3,
            ..Default::default()
        },
        Fields {
            l2_gain: 7,
            ..Default::default()
        },
        Fields {
            l2_vq: 0x7f,
            ..Default::default()
        },
        Fields {
            l2x: [0xf; 3],
            l2x_bit: 1,
            ..Default::default()
        },
    ];
    let mut count = [0u8; 80];
    for p in parts {
        for (c, b) in count.iter_mut().zip(p.to_bits()) {
            *c += b;
        }
    }
    assert_eq!(count, [1u8; 80]);
}

/// 保護される 36 ビット（0–35）の中身: b0 の上位 6、b2 の上位 4、b3 の上位 7、b4 の上位 5、高次係数の上位 4×3 と 2。
#[test]
fn protected_bits_hold_the_msbs() {
    let f = Fields {
        b0: 0x7f,
        ..Default::default()
    }
    .to_bits();
    assert_eq!(f[0..6], [1; 6]);
    assert_eq!(f[79], 1);
    let f = Fields {
        b3: 0x1ff,
        ..Default::default()
    }
    .to_bits();
    assert_eq!(f[10..17], [1; 7]);
    assert_eq!(f[58..60], [1; 2]);
}

#[test]
fn frame_kinds_by_b0() {
    let mk = |b0| {
        frame::unpack(
            &Fields {
                b0,
                ..Default::default()
            }
            .to_bits(),
        )
    };
    for b0 in 0..=123 {
        assert!(matches!(mk(b0), Frame::Voice(_)), "b0 = {b0}");
    }
    assert!(matches!(mk(124), Frame::Noise(_)));
    assert_eq!(mk(125), Frame::Erasure);
    assert_eq!(mk(127), Frame::Erasure);
    // b0 = 126 で他が 0: 番号は TONE_TOP[0] = 4 → 128（DTMF）で有効
    assert_eq!(
        mk(126),
        Frame::Tone(ToneFields {
            index: 128,
            amplitude: 0
        })
    );
}

#[test]
fn tone_roundtrip_and_validity() {
    for index in 0..=255u8 {
        for amplitude in [0u8, 1, 128, 255] {
            let t = ToneFields { index, amplitude };
            let s = frame::pack(&Frame::Tone(t));
            assert_eq!(Fields::from_bits(&s).b0, 126);
            assert_eq!(frame::tone_fields(&s), t);
            let expect = if frame::tone_is_valid(index) {
                Frame::Tone(t)
            } else {
                Frame::Erasure
            };
            assert_eq!(frame::unpack(&s), expect);
        }
    }
    assert!(frame::tone_is_valid(5) && frame::tone_is_valid(122));
    assert!(frame::tone_is_valid(128) && frame::tone_is_valid(147));
    assert!(!frame::tone_is_valid(4) && !frame::tone_is_valid(123) && !frame::tone_is_valid(148));
}
