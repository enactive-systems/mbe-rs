//! 全速度の通しの復号器（BABA §7.6〜7.8、§8〜9、§11）の振る舞い。
#[path = "support/imbe_frames.rs"]
mod imbe_frames;

use mbe::imbe::decoder::{Decoder, FrameAction, MUTE_AFTER_INVALID, RepeatRule};
use mbe::imbe::{FecResult, ImbeFrame, fec};

fn frames(n: usize) -> Vec<[u16; 8]> {
    imbe_frames::speech_like(n, 0x00de_c0de)
        .into_iter()
        .map(|(_, info, _)| info)
        .collect()
}

fn clean(info: [u16; 8]) -> FecResult {
    FecResult {
        info,
        errors: [0; 7],
        soft: false,
    }
}

/// 誤りの無いフレームは全部 Normal で、144 ビット・ダイビット・LLR・符号ベクトルのどの入口でも同じ PCM になる。
#[test]
fn every_entry_point_gives_the_same_pcm() {
    let fs = frames(60);
    let mut a = Decoder::new();
    let mut b = Decoder::new();
    let mut c = Decoder::new();
    let mut d = Decoder::new();
    for info in fs {
        let bits = fec::encode_frame(info);
        let llr: [f32; 144] = core::array::from_fn(|t| if bits[t] == 1 { 3.0 } else { -3.0 });
        let oa = a.decode_bits(&bits);
        let ob = b.decode_dibits(&fec::bits_to_dibits(&bits));
        let oc = c.decode_soft(&llr);
        let od = d.decode_vectors(fec::encode(info));
        assert_eq!(oa.action, FrameAction::Normal);
        assert_eq!(oa.pcm, ob.pcm);
        assert_eq!(oa.pcm, oc.pcm);
        assert_eq!(oa.pcm, od.pcm);
        assert!(matches!(oa.frame, ImbeFrame::Voice(_)));
    }
}

/// b0 が 208..=255 のフレームは繰り返し（§7.7）。合成に使う値は前の有効なフレームのもの、予測の記憶は変わらない。
#[test]
fn reserved_b0_repeats_the_previous_frame() {
    let fs = frames(10);
    let mut dec = Decoder::new();
    let mut last = None;
    for &info in &fs[..5] {
        last = Some(dec.decode(&clean(info)));
    }
    let last = last.unwrap();
    let (mem, lp) = {
        let (m, l) = dec.param_decoder().memory();
        (*m, l)
    };
    let mut bad = fs[5];
    bad[0] = (bad[0] & 0x3f) | (55 << 6); // b0 = 220..223
    let o = dec.decode(&clean(bad));
    assert_eq!(o.action, FrameAction::Repeat);
    assert!(matches!(o.frame, ImbeFrame::Invalid { b0 } if b0 >= 220));
    assert_eq!(o.params.w0, last.params.w0);
    assert_eq!(o.params.m, last.params.m);
    assert_eq!(o.params.voiced, last.params.voiced);
    let (m2, l2) = dec.param_decoder().memory();
    assert_eq!((*m2, l2), (mem, lp));
}

/// 式 97・98: ε0 ≥ 2 かつ ε_T ≥ 10 + 40 ε_R なら繰り返し。ε0 = 1 なら ε_T が大きくても通す。
#[test]
fn eq_97_98_trigger_a_repeat() {
    let fs = frames(4);
    let mut dec = Decoder::new();
    dec.decode(&clean(fs[0]));
    let mut f = clean(fs[1]);
    f.errors = [2, 3, 3, 2, 0, 0, 0]; // ε_T = 10、ε_R = 0.00365 ⟹ 10 + 0.146 > 10 で通る
    assert_eq!(dec.decode(&f).action, FrameAction::Normal);
    let mut dec = Decoder::new();
    dec.decode(&clean(fs[0]));
    let mut f = clean(fs[1]);
    f.errors = [2, 3, 3, 3, 0, 0, 0]; // ε_T = 11 ≥ 10 + 40·0.004015
    assert_eq!(dec.decode(&f).action, FrameAction::Repeat);
    let mut f = clean(fs[2]);
    f.errors = [1, 3, 3, 3, 1, 1, 1];
    assert_eq!(dec.decode(&f).action, FrameAction::Normal);
}

/// 軟判定の結果には既定で SOFT（ε0 ≥ 3 かつ ε_T ≥ 14 + 40 ε_R）。規格の規則も選べる。
#[test]
fn soft_results_use_the_soft_rule() {
    let fs = frames(2);
    let mut f = clean(fs[1]);
    f.soft = true;
    f.errors = [2, 3, 3, 3, 0, 0, 0];
    let mut dec = Decoder::new();
    dec.decode(&clean(fs[0]));
    assert_eq!(dec.decode(&f).action, FrameAction::Normal);
    let mut dec = Decoder::with_rules(RepeatRule::STANDARD, RepeatRule::STANDARD, u32::MAX);
    dec.decode(&clean(fs[0]));
    assert_eq!(dec.decode(&f).action, FrameAction::Repeat);
}

/// §7.8: ε_R > .0875 で消音。出力は [−5, 5] の雑音。
#[test]
fn high_error_rate_mutes() {
    let fs = frames(40);
    let mut dec = Decoder::new();
    let mut muted = false;
    for &info in &fs {
        let mut f = clean(info);
        f.errors = [0, 5, 5, 5, 1, 1, 1]; // ε0 = 0 なので繰り返しにはならない。ε_T = 17 ⟹ ε_R → 0.124（24 枚目で .0875 を超える）
        let o = dec.decode(&f);
        if o.e_r > 0.0875 {
            assert_eq!(o.action, FrameAction::Mute);
            assert!(o.pcm.iter().all(|&x| (-5..=5).contains(&x)));
            muted = true;
        } else {
            assert_eq!(o.action, FrameAction::Normal);
        }
    }
    assert!(muted);
}

/// 失われたフレームは繰り返し、4 枚続くと消音（本実装の選択）。`u32::MAX` なら繰り返し続ける（規格どおり）。
#[test]
fn lost_frames_repeat_then_mute() {
    let fs = frames(3);
    let mut dec = Decoder::new();
    for &info in &fs {
        dec.decode(&clean(info));
    }
    for k in 1..=6 {
        let o = dec.decode_lost();
        assert_eq!(o.frame, ImbeFrame::Lost);
        let want = if k < MUTE_AFTER_INVALID {
            FrameAction::Repeat
        } else {
            FrameAction::Mute
        };
        assert_eq!(o.action, want, "{k} 枚目");
    }
    let mut dec = Decoder::with_rules(RepeatRule::STANDARD, RepeatRule::SOFT, u32::MAX);
    dec.decode(&clean(fs[0]));
    for _ in 0..10 {
        assert_eq!(dec.decode_lost().action, FrameAction::Repeat);
    }
    // 有効なフレームが来れば通常に戻る
    assert_eq!(dec.decode(&clean(fs[1])).action, FrameAction::Normal);
}

/// 初期状態から最初が失われたフレームなら、付属書 A の前フレームの値（振幅 0）を繰り返す＝無音。
#[test]
fn cold_start_lost_frame_is_silent() {
    let mut dec = Decoder::new();
    let o = dec.decode_lost();
    assert_eq!(o.action, FrameAction::Repeat);
    assert_eq!(o.params.l, 30);
    assert!(o.pcm.iter().all(|&x| x == 0));
}

/// `reset` で初期状態に戻る（同じ列で同じ PCM）。
#[test]
fn reset_restores_the_initial_state() {
    let fs = frames(30);
    let mut dec = Decoder::new();
    let first: Vec<[i16; 160]> = fs.iter().map(|&i| dec.decode(&clean(i)).pcm).collect();
    dec.reset();
    let again: Vec<[i16; 160]> = fs.iter().map(|&i| dec.decode(&clean(i)).pcm).collect();
    assert_eq!(first, again);
    assert!(
        first.iter().flatten().any(|&x| x.abs() > 100),
        "音が出ている"
    );
}
