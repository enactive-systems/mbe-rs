//! 半速度の通しの復号器（BABA-1 §5.5〜5.7、§7.3）。

use mbe::FRAME_SAMPLES;
use mbe::enhance::enhance;
use mbe::halfrate::decoder::{Decoder, FrameAction, Output};
use mbe::halfrate::frame::pack;
use mbe::halfrate::params::ParamDecoder;
use mbe::halfrate::{FecResult, HalfRateFrame, ToneFields, VoiceFields};

/// BABA-1 式 56 の係数。
const ER_DECAY: f32 = 0.95;
const ER_GAIN: f32 = 0.001064;
/// §5.7 の消音のしきい値（ε_R > .096）。
const ER_MUTE: f32 = 0.096;
/// §5.7: 4 枚目の連続した無効フレームで消音する ⟹ 繰り返しは 3 回まで。
const MAX_REPEATS: usize = 3;

/// 誤りなしの FecResult。
fn clean(f: &HalfRateFrame) -> FecResult {
    with_errors(f, [0, 0])
}

fn with_errors(f: &HalfRateFrame, errors: [u8; 2]) -> FecResult {
    FecResult {
        info: pack(f),
        errors,
        c0_uncorrectable: errors[0] >= 4,
        soft: false,
        hard_errors: errors,
    }
}

/// 有声の多い、大きめの利得の音声フレーム（n で少しずつ欄を変える）。
fn voice(n: usize) -> HalfRateFrame {
    HalfRateFrame::Voice(VoiceFields {
        b: [
            (30 + (n * 7) % 60) as u16,
            (n % 3) as u16,
            (24 + n % 6) as u16,
            ((n * 37) % 512) as u16,
            ((n * 13) % 128) as u16,
            (n % 32) as u16,
            (n % 16) as u16,
            ((n + 5) % 16) as u16,
            (n % 8) as u16,
        ],
    })
}

fn rms(pcm: &[i16]) -> f64 {
    (pcm.iter().map(|&v| (v as f64).powi(2)).sum::<f64>() / pcm.len() as f64).sqrt()
}

fn assert_finite(o: &Output) {
    for l in 1..=o.params.l {
        assert!(o.params.m[l].is_finite(), "M̄{l} が有限でない");
    }
    assert!(o.e_r.is_finite());
}

#[test]
fn clean_voice_sequence_is_normal() {
    let mut d = Decoder::new();
    for n in 0..50 {
        let o = d.decode(&clean(&voice(n)));
        assert_eq!(o.action, FrameAction::Normal, "フレーム {n}");
        assert_eq!(o.e_r, 0.0);
        assert_finite(&o);
    }
}

/// 音声 5 枚 → 失われたフレーム 12 枚。
fn voice_then_lost(d: &mut Decoder) -> Vec<Output> {
    for n in 0..5 {
        assert_eq!(d.decode(&clean(&voice(n))).action, FrameAction::Normal);
    }
    (0..12).map(|_| d.decode_lost()).collect()
}

#[test]
fn erasures_repeat_then_mute() {
    let mut d = Decoder::new();
    let outs = voice_then_lost(&mut d);
    for (i, o) in outs.iter().enumerate() {
        let want = if i < MAX_REPEATS {
            FrameAction::Repeat
        } else {
            FrameAction::Mute
        };
        assert_eq!(o.action, want, "失われたフレーム {i}");
        assert_eq!(o.frame, HalfRateFrame::Erasure);
        assert_finite(o);
        if o.action == FrameAction::Mute {
            // §5.7: 合成を通さず、[−5, 5] の一様な雑音（快適雑音）を出す
            assert!(o.pcm.iter().all(|&v| (-5..=5).contains(&v)), "{:?}", o.pcm);
        }
    }
    // 繰り返しは前のフレームの音を出す（無音ではない）
    assert!(rms(&outs[0].pcm) > 10.0);

    // 受信した消失フレーム（b0 = 120..=123）も同じ規則
    let mut d = Decoder::new();
    d.decode(&clean(&voice(0)));
    let acts: Vec<_> = (0..5)
        .map(|_| d.decode(&clean(&HalfRateFrame::Erasure)).action)
        .collect();
    assert_eq!(
        acts,
        [
            FrameAction::Repeat,
            FrameAction::Repeat,
            FrameAction::Repeat,
            FrameAction::Mute,
            FrameAction::Mute
        ]
    );
}

#[test]
fn voice_resumes_after_long_mute() {
    let mut d = Decoder::new();
    let lost = voice_then_lost(&mut d);
    let mute_pcm: Vec<i16> = lost
        .iter()
        .filter(|o| o.action == FrameAction::Mute)
        .flat_map(|o| o.pcm)
        .collect();
    let back: Vec<Output> = (0..10).map(|n| d.decode(&clean(&voice(n + 20)))).collect();
    for (i, o) in back.iter().enumerate() {
        // 有効なフレームが来れば連続回数は戻る（最初の 1 枚から Normal）
        assert_eq!(o.action, FrameAction::Normal, "再開後 {i}");
    }
    let voice_pcm: Vec<i16> = back[5..].iter().flat_map(|o| o.pcm).collect();
    let (rv, rm) = (rms(&voice_pcm), rms(&mute_pcm));
    assert!(
        20.0 * (rv / rm).log10() >= 20.0,
        "音声 {rv:.1} 対 消音 {rm:.1}"
    );
}

#[test]
fn tone_and_silence_do_not_touch_gain_memory() {
    let a = voice(1);
    let b = voice(2);
    let tone = HalfRateFrame::Tone(ToneFields {
        index: 32,
        amplitude: 100,
    });
    let silence = HalfRateFrame::Silence;

    let mut d1 = Decoder::new();
    d1.decode(&clean(&a));
    let ot = d1.decode(&clean(&tone));
    assert_eq!(ot.action, FrameAction::Normal);
    assert!(rms(&ot.pcm) > 100.0, "トーンが鳴る");
    let os = d1.decode(&clean(&silence));
    assert_eq!(os.action, FrameAction::Normal);
    let b1 = d1.decode(&clean(&b));

    let mut d2 = Decoder::new();
    d2.decode(&clean(&a));
    let b2 = d2.decode(&clean(&b));

    assert!((b1.params.gamma - b2.params.gamma).abs() < 1e-6);
    // 対数振幅の予測の記憶（式 43 の Λ̃l(−1)）も音声 A のまま
    for l in 1..=b1.params.l {
        assert!(
            (b1.params.log2_m[l] - b2.params.log2_m[l]).abs() < 1e-6,
            "l={l}"
        );
    }
}

#[test]
fn repeat_condition_follows_spec() {
    // (ε0, ε1, 期待): §5.6 の ε0 ≥ 4、または式 57・58（ε0 ≥ 2 かつ ε_T ≥ 6）
    let cases: [([u8; 2], FrameAction); 9] = [
        ([0, 0], FrameAction::Normal),
        ([3, 0], FrameAction::Normal),
        ([3, 2], FrameAction::Normal),
        ([4, 0], FrameAction::Repeat),
        ([5, 3], FrameAction::Repeat),
        ([2, 3], FrameAction::Normal),
        ([2, 4], FrameAction::Repeat),
        ([3, 3], FrameAction::Repeat),
        ([1, 5], FrameAction::Normal),
    ];
    for (errors, want) in cases {
        let mut d = Decoder::new();
        d.decode(&clean(&voice(0)));
        let o = d.decode(&with_errors(&voice(1), errors));
        assert_eq!(o.action, want, "ε = {errors:?}");
        // 式 55・56
        let e_t = (errors[0] + errors[1]) as f32;
        assert!((o.e_r - ER_GAIN * e_t).abs() < 1e-9, "ε_R = {}", o.e_r);
    }

    // c̃0 の訂正不能（拡張 Golay が 4 誤りを検出 = ε0 ≥ 4）は繰り返し
    let mut d = Decoder::new();
    d.decode(&clean(&voice(0)));
    let mut f = with_errors(&voice(1), [4, 0]);
    f.c0_uncorrectable = true;
    assert_eq!(d.decode(&f).action, FrameAction::Repeat);

    // 繰り返しのフレームは利得の記憶を変えない: 次の音声は繰り返しが無いときと同じ γ
    let mut d1 = Decoder::new();
    d1.decode(&clean(&voice(0)));
    d1.decode(&with_errors(&voice(7), [4, 0]));
    let g1 = d1.decode(&clean(&voice(1))).params.gamma;
    let mut d2 = Decoder::new();
    d2.decode(&clean(&voice(0)));
    let g2 = d2.decode(&clean(&voice(1))).params.gamma;
    assert!((g1 - g2).abs() < 1e-6);

    // 規格に無いトーン番号は消失として繰り返す（§7.3）
    let mut d = Decoder::new();
    d.decode(&clean(&voice(0)));
    let bad = HalfRateFrame::Tone(ToneFields {
        index: 200,
        amplitude: 100,
    });
    assert_eq!(d.decode(&clean(&bad)).action, FrameAction::Repeat);
}

/// 軟判定の結果（`FecResult::soft`）には既定で `RepeatRule::SOFT`（ε0 ≥ 6、または ε0 ≥ 3 かつ ε_T ≥ 8）と c1 の条件
/// ε1 ≥ 6 を掛け、軟判定の c0 の訂正不能（距離 ≥ 4）だけでは繰り返さない。ε_R は既定で `hard_errors` で更新する。
/// `Decoder::standard` で全部を規格どおりに戻せ、`reset` は規則を保つ。
#[test]
fn soft_results_use_the_soft_repeat_rule() {
    use mbe::halfrate::decoder::{ErrorRateRule, RepeatRule, SOFT_C1_LIMIT};
    assert_eq!(SOFT_C1_LIMIT, 6);
    // 硬判定の ε は 3 か 4（c0 の 4 誤り検出）で頭打ちになるので、それらしい値を添える
    let soft = |errors: [u8; 2]| {
        let mut f = with_errors(&voice(1), errors);
        f.soft = true;
        f.hard_errors = [errors[0].min(4), errors[1].min(3)];
        f
    };
    let cases: [([u8; 2], FrameAction, FrameAction); 10] = [
        // (ε, 既定の扱い, 規格の扱い)
        ([0, 0], FrameAction::Normal, FrameAction::Normal),
        ([4, 0], FrameAction::Normal, FrameAction::Repeat),
        ([5, 2], FrameAction::Normal, FrameAction::Repeat),
        ([6, 0], FrameAction::Repeat, FrameAction::Repeat),
        ([3, 4], FrameAction::Normal, FrameAction::Repeat),
        ([3, 5], FrameAction::Repeat, FrameAction::Repeat),
        ([2, 7], FrameAction::Repeat, FrameAction::Repeat),
        ([1, 5], FrameAction::Normal, FrameAction::Normal),
        // c1 の条件（ε1 ≥ 6）だけで無効
        ([1, 6], FrameAction::Repeat, FrameAction::Normal),
        ([0, 8], FrameAction::Repeat, FrameAction::Normal),
    ];
    for (errors, want_soft, want_std) in cases {
        let f = soft(errors);
        for (mut d, want, e_t) in [
            (Decoder::new(), want_soft, f.hard_error_total()),
            (Decoder::standard(), want_std, f.error_total()),
        ] {
            d.decode(&clean(&voice(0)));
            let o = d.decode(&f);
            assert_eq!(o.action, want, "ε = {errors:?}");
            // ε_R は既定では硬判定の ε、規格どおりでは ε（距離）で更新する
            assert!(
                (o.e_r - ER_GAIN * e_t as f32).abs() < 1e-9,
                "ε = {errors:?}"
            );
        }
    }
    // `with_rules` は繰り返しの規則だけを変える（c1 の条件は既定のまま）
    let mut d = Decoder::with_rules(RepeatRule::STANDARD, RepeatRule::STANDARD);
    d.decode(&clean(&voice(0)));
    assert_eq!(d.decode(&soft([1, 6])).action, FrameAction::Repeat);
    let mut d = Decoder::new().with_soft_c1_limit(None);
    d.decode(&clean(&voice(0)));
    assert_eq!(d.decode(&soft([1, 6])).action, FrameAction::Normal);
    // ε_R の規則を規格どおりにすると距離で更新する
    let mut d = Decoder::new().with_error_rate(ErrorRateRule::STANDARD);
    let o = d.decode(&soft([5, 2]));
    assert!((o.e_r - ER_GAIN * 7.0).abs() < 1e-9);
    // 硬判定の結果は既定でも規格どおり（c0 の訂正不能も繰り返し、c1 の条件は掛けない）
    let mut d = Decoder::new();
    d.decode(&clean(&voice(0)));
    assert_eq!(
        d.decode(&with_errors(&voice(1), [4, 0])).action,
        FrameAction::Repeat
    );
    assert_eq!(
        d.decode(&with_errors(&voice(2), [0, 3])).action,
        FrameAction::Normal
    );
    // reset は規則を保つ
    let mut d = Decoder::standard();
    d.reset();
    d.decode(&clean(&voice(0)));
    assert_eq!(d.decode(&soft([4, 0])).action, FrameAction::Repeat);
    let o = d.decode(&soft([1, 6]));
    assert_eq!(o.action, FrameAction::Normal);
}

/// 軟判定の結果の ε_R の消音は、既定では硬判定の ε で数えるので、距離が大きくても硬判定の ε が小さければ消音しない
/// （規格どおりの ε_R では消音する）。消音の閾値は `ErrorRateRule::mute` で変えられる。
#[test]
fn soft_error_rate_uses_hard_errors() {
    use mbe::halfrate::decoder::{ErrorRateRule, ErrorSource};
    // 距離 ε = [2, 4]（ε_T 6 → 定常の ε_R 0.128 > .096）、硬判定の ε = [1, 2]（ε_T 3 → 0.064）
    let f = |n: usize| {
        let mut f = with_errors(&voice(n), [2, 4]);
        f.soft = true;
        f.hard_errors = [1, 2];
        f
    };
    let count_mute = |mut d: Decoder| {
        (0..200)
            .filter(|&n| d.decode(&f(n)).action == FrameAction::Mute)
            .count()
    };
    assert_eq!(count_mute(Decoder::new()), 0);
    assert!(count_mute(Decoder::standard()) > 150);
    assert!(count_mute(Decoder::new().with_error_rate(ErrorRateRule::STANDARD)) > 150);
    // 閾値を上げれば距離で数えても消音しない
    let high = ErrorRateRule {
        source: ErrorSource::Errors,
        mute: 0.2,
    };
    assert_eq!(count_mute(Decoder::new().with_error_rate(high)), 0);
    // 硬判定の ε が大きければ既定でも消音する
    let mut d = Decoder::new();
    let muted = (0..200)
        .filter(|&n| {
            let mut g = f(n);
            g.hard_errors = [2, 4];
            d.decode(&g).action == FrameAction::Mute
        })
        .count();
    assert!(muted > 150, "{muted}");
}

#[test]
fn error_rate_mutes_above_threshold() {
    // ε_T = 5（ε0 = 1 なので繰り返しにはならない）を続けると ε_R は 0.1064 へ近づき、
    // 式 56 で初めて .096 を超えたフレームから消音する（§5.7）
    let mut d = Decoder::new();
    let mut e_r = 0.0f32;
    let mut first_mute = None;
    for n in 0..80 {
        let o = d.decode(&with_errors(&voice(n), [1, 4]));
        e_r = ER_DECAY * e_r + ER_GAIN * 5.0;
        assert!(
            (o.e_r - e_r).abs() < 1e-6,
            "フレーム {n}: {} 対 {e_r}",
            o.e_r
        );
        let want = if e_r > ER_MUTE {
            FrameAction::Mute
        } else {
            FrameAction::Normal
        };
        assert_eq!(o.action, want, "フレーム {n} ε_R = {e_r}");
        if want == FrameAction::Mute && first_mute.is_none() {
            first_mute = Some(n);
        }
    }
    // 0.1064·(1 − 0.95^(n+1)) > .096 ⟹ n + 1 ≥ 46
    assert_eq!(first_mute, Some(45));

    // ε_T = 4 では定常値 0.08512 < .096 で消音しない
    let mut d = Decoder::new();
    for n in 0..200 {
        assert_eq!(
            d.decode(&with_errors(&voice(n), [1, 3])).action,
            FrameAction::Normal
        );
    }
}

#[test]
fn lost_frames_leave_error_rate_unchanged() {
    let mut d = Decoder::new();
    let e = d.decode(&with_errors(&voice(0), [1, 2])).e_r;
    assert!(e > 0.0);
    assert_eq!(d.decode_lost().e_r, e);
}

#[test]
fn reset_restores_initial_state() {
    let mut d = Decoder::new();
    let first: Vec<i16> = (0..3)
        .flat_map(|n| d.decode(&clean(&voice(n))).pcm)
        .collect();
    for _ in 0..6 {
        d.decode_lost();
    }
    d.reset();
    let again: Vec<i16> = (0..3)
        .flat_map(|n| d.decode(&clean(&voice(n))).pcm)
        .collect();
    assert_eq!(first, again);
}

#[test]
fn random_vectors_never_panic() {
    // xorshift32（固定 seed）
    let mut s: u32 = 0x1234_5678;
    let mut next = || {
        s ^= s << 13;
        s ^= s >> 17;
        s ^= s << 5;
        s
    };
    let mut d = Decoder::new();
    let mut counts = [0usize; 3];
    for _ in 0..20_000 {
        let c = [
            next() & 0xff_ffff,
            next() & 0x7f_ffff,
            next() & 0x7ff,
            next() & 0x3fff,
        ];
        let o = d.decode_vectors(c);
        assert_eq!(o.pcm.len(), FRAME_SAMPLES);
        assert_finite(&o);
        counts[o.action as usize] += 1;
    }
    // 乱数の語はほとんど c0 で誤るので、ε_R がすぐ .096 を超えて消音が大半になる
    assert!(counts[2] > counts[0], "{counts:?}");

    // 通常の経路（音声・無音・トーンの合成）を乱数の欄で通す: 誤りなしの FecResult
    let mut d = Decoder::new();
    let mut normal = 0;
    for _ in 0..5_000 {
        let f = FecResult {
            info: [
                (next() & 0xfff) as u16,
                (next() & 0xfff) as u16,
                (next() & 0x7ff) as u16,
                (next() & 0x3fff) as u16,
            ],
            errors: [0, 0],
            c0_uncorrectable: false,
            soft: false,
            hard_errors: [0, 0],
        };
        let o = d.decode(&f);
        assert_finite(&o);
        normal += (o.action == FrameAction::Normal) as usize;
    }
    assert!(normal > 4_000, "通常 {normal}");
}

#[test]
fn edge_fields_stay_finite() {
    // b0 = 0・119（L の端）、各欄の最大、全部 0
    let maxed = [119u16, 31, 31, 511, 127, 31, 15, 15, 7];
    let frames = [
        [0u16, 0, 0, 0, 0, 0, 0, 0, 0],
        [119, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 31, 31, 511, 127, 31, 15, 15, 7],
        maxed,
        [60, 0, 31, 0, 0, 0, 0, 0, 0],
    ];
    let mut d = Decoder::new();
    for _ in 0..20 {
        for b in frames {
            let o = d.decode(&clean(&HalfRateFrame::Voice(VoiceFields { b })));
            assert_eq!(o.action, FrameAction::Normal);
            assert_finite(&o);
        }
    }
}

#[test]
fn repeat_uses_synthesized_amplitudes_after_smoothing() {
    // 誤りなしで τ_M = 20480（BABA 式 115）。A_M = Σ M̄l > 20480 の大きな音声なら γ_M < 1 で縮む（式 116）。
    // 式 63・64: 繰り返しの M̄l(0) = 前フレームで合成に使った M̄l(−1)（強調と γ_M の後）、式 62: ṽl(0) = ṽl(−1)（合成に使った判定）。
    // 同じ大きな音声を 2 枚（式 26 の 0.5 γ̃(−1) で利得が上がる）
    let loud = HalfRateFrame::Voice(VoiceFields {
        b: [119, 0, 31, 448, 80, 0, 0, 0, 0],
    });
    let HalfRateFrame::Voice(v) = loud else {
        unreachable!()
    };
    let mut pd = ParamDecoder::new();
    pd.decode_voice(&v);
    let raw = pd.decode_voice(&v);
    let mut enhanced = raw.clone();
    enhance(&mut enhanced);
    let a_m: f32 = (1..=enhanced.l).map(|l| enhanced.m[l]).sum();
    assert!(a_m > 20480.0, "A_M = {a_m} が τ_M を超えない（試験の前提）");

    let mut d = Decoder::new();
    d.decode(&clean(&loud));
    let o = d.decode(&clean(&loud));
    assert_eq!(o.action, FrameAction::Normal);
    let sum: f32 = (1..=o.params.l).map(|l| o.params.m[l]).sum();
    assert!(
        (sum - 20480.0).abs() < 0.5,
        "γ_M で A_M = τ_M へ縮む: {sum}"
    );

    let r = d.decode_lost();
    assert_eq!(r.action, FrameAction::Repeat);
    assert_eq!(r.params.l, o.params.l);
    assert_eq!(r.params.w0, o.params.w0);
    assert_eq!(r.params.m, o.params.m, "M̄l(0) = M̄l(−1)");
    assert_eq!(
        r.params.voiced, o.params.voiced,
        "ṽl(0) = ṽl(−1)（合成に使った判定）"
    );
    // 2 回目の繰り返しも同じ値
    assert_eq!(d.decode_lost().params.m, o.params.m);
}

#[test]
fn repeat_uses_synthesized_voicing() {
    // ε_R > .005 で V_M が有限になり（BABA 式 112）、大きな無声の高調波が式 113 で有声へ変わる。
    // 繰り返しの ṽl(−1)（式 62）は合成に使った判定＝式 113 の後（コントローラの裁定）。
    // 大きな全無声に近い音声を 2 枚。2 枚目だけ ε_T = 5: ε_R = .00532 > .005
    let f = HalfRateFrame::Voice(VoiceFields {
        b: [119, 16, 31, 448, 80, 0, 0, 0, 0],
    });
    let HalfRateFrame::Voice(v) = f else {
        unreachable!()
    };
    let mut pd = ParamDecoder::new();
    pd.decode_voice(&v);
    let raw = pd.decode_voice(&v);
    let mut d = Decoder::new();
    d.decode(&clean(&f));
    let o = d.decode(&with_errors(&f, [1, 4]));
    assert_eq!(o.action, FrameAction::Normal);
    let flipped = (1..=o.params.l)
        .filter(|&l| o.params.voiced[l] != raw.voiced[l])
        .count();
    assert!(
        flipped > 0,
        "式 113 で有声へ変わる高調波がある（試験の前提）"
    );
    let r = d.decode_lost();
    assert_eq!(r.action, FrameAction::Repeat);
    assert_eq!(r.params.voiced, o.params.voiced, "式 113 の後の判定");
    assert_ne!(r.params.voiced, raw.voiced, "式 113 の前の判定ではない");
    assert_eq!(r.params.m, o.params.m);
}

#[test]
fn decoder_clone_continues_identically() {
    // `Decoder` は Clone: 途中で複製した 2 つは同じ入力に同じ出力を出す（状態を全部持つ）。
    let mut d = Decoder::new();
    for n in 0..10 {
        d.decode(&clean(&voice(n)));
    }
    d.decode_lost();
    let mut e = d.clone();
    assert!(!format!("{e:?}").is_empty());
    for n in 10..30 {
        let f = if n % 7 == 0 {
            with_errors(&voice(n), [2, 4])
        } else {
            clean(&voice(n))
        };
        let (a, b) = (d.decode(&f), e.decode(&f));
        assert_eq!(a.pcm, b.pcm, "フレーム {n}");
        assert_eq!(a.action, b.action);
    }
}

#[test]
fn error_rate_mutes_invalid_frames_too() {
    // 本実装の選択: §5.7 の ε_R > .096 の消音は、連続 3 枚以下の無効フレームにも掛ける（繰り返しにしない）。
    // ε_T = 5（ε0 = 1）の有効なフレームで、次に ε_T = 8 が来れば .096 を超えるところまで ε_R を上げる。
    let mut d = Decoder::new();
    let mut e_r = 0.0f32;
    let mut n = 0;
    while ER_DECAY * e_r + ER_GAIN * 8.0 <= ER_MUTE {
        let o = d.decode(&with_errors(&voice(n), [1, 4]));
        e_r = ER_DECAY * e_r + ER_GAIN * 5.0;
        assert!(o.e_r <= ER_MUTE);
        assert_eq!(o.action, FrameAction::Normal);
        n += 1;
    }
    // 次の 1 枚は無効（ε0 = 4、ε_T = 8）で、ε_R が .096 を超える: 連続無効は 1 枚目だが消音
    let o = d.decode(&with_errors(&voice(n), [4, 4]));
    assert!(o.e_r > ER_MUTE, "ε_R = {}", o.e_r);
    assert_eq!(o.action, FrameAction::Mute);
}

/// `decode_mute`: 繰り返しを挟まずすぐ消音し（快適雑音）、続く `decode_lost` も消音のまま、
/// 有効なフレームが来ればその 1 枚目から通常の合成に戻る。ε_R は変えない。
#[test]
fn decode_mute_mutes_immediately_and_recovers() {
    let mut d = Decoder::new();
    for n in 0..5 {
        assert_eq!(d.decode(&clean(&voice(n))).action, FrameAction::Normal);
    }
    let e_r0 = d.decode(&with_errors(&voice(5), [1, 1])).e_r;
    assert!(e_r0 > 0.0);
    let m = d.decode_mute();
    assert_eq!(m.action, FrameAction::Mute);
    assert_eq!(m.frame, HalfRateFrame::Erasure);
    assert_eq!(m.e_r, e_r0, "ε_R は変えない");
    assert!(m.pcm.iter().all(|&v| (-5..=5).contains(&v)), "{:?}", m.pcm);
    assert!(m.pcm.iter().any(|&v| v != 0), "快適雑音（全 0 ではない）");
    assert_finite(&m);
    // 消音のあとの失われたフレームは繰り返しへ戻らない
    for i in 0..3 {
        let o = d.decode_lost();
        assert_eq!(o.action, FrameAction::Mute, "消音後の失われたフレーム {i}");
    }
    // 有効なフレームで戻る（最初の 1 枚から Normal、音が出る）
    let back: Vec<Output> = (0..8).map(|n| d.decode(&clean(&voice(n + 20)))).collect();
    assert!(back.iter().all(|o| o.action == FrameAction::Normal));
    let pcm: Vec<i16> = back[3..].iter().flat_map(|o| o.pcm).collect();
    assert!(rms(&pcm) > 100.0, "再開後の音声 {:.1}", rms(&pcm));
}

/// 消音から戻ったあとの合成は、`decode_lost` を 4 回重ねて消音へ入った場合と同じ
/// （どちらも合成器を初期値へ戻し、前のパラメータは最後の有効なフレームのまま）。
#[test]
fn decode_mute_resumes_like_a_lost_run_mute() {
    let run = |immediate: bool| {
        let mut d = Decoder::new();
        for n in 0..5 {
            d.decode(&clean(&voice(n)));
        }
        if immediate {
            d.decode_mute();
        } else {
            for _ in 0..4 {
                d.decode_lost();
            }
        }
        (0..6)
            .flat_map(|n| d.decode(&clean(&voice(n + 30))).pcm)
            .collect::<Vec<i16>>()
    };
    assert_eq!(run(true), run(false));
}
