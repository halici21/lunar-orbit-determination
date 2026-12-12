# İspattan koda eşleme (EU M9)

Bu belge, Lean 4 ile makinede denetlenen Kalman teoremlerini üretim koduna bağlar. İspatlar depo dışındaki
`lean_spec` projesindedir (Lean `v4.37.0-rc2`, Mathlib `v4.37.0-rc2`; dal `m9-kalman`, ispat commit `94b29f1`). Teorem ifadeleri ispattan önce
`9f61447` commit'inde donduruldu. Program: [ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M9.

"Lean'de ispatlı" şu anlama gelir:

- `lake build` hatasız biter ve hiçbir bildirim `sorry` kullanmaz.
- `#print axioms` yalnız `propext`, `Classical.choice` ve `Quot.sound` aksiyomlarını listeler
  (`scripts/check_axioms.sh`).

İspat, gerçel sayılar üzerindeki matematiksel ifadeyi kapsar. Kodun float64 hesabını kapsamaz. Kodun
aynı ifadeyi hesapladığını [`tests/test_kalman_lean.py`](../../tests/test_kalman_lean.py) sayısal olarak denetler.

| Kimlik | Lean teoremi | İfade | Kod | Durum |
|---|---|---|---|---|
| KJ-1 | `LunarSpec.joseph_eq_standard` | En iyi kazançla Joseph biçimi = `(I − K H) P` | `ekf.ekf_update` (Joseph biçimi) | Lean'de ispatlı; sayısal sınandı |
| KJ-2 | `LunarSpec.standard_isSymm` | `(I − K H) P` simetriktir | `ekf.ekf_update` | Lean'de ispatlı; sayısal sınandı |
| KJ-3 | `LunarSpec.joseph_posSemidef` | Her kazanç için Joseph biçimi pozitif yarı tanımlıdır | `ekf.ekf_update` | Lean'de ispatlı; sayısal sınandı |
| KI-1 | `LunarSpec.information_form_eq` | `(P⁻¹ + Hᵀ R⁻¹ H)⁻¹ = (I − K H) P` (Woodbury) | `information_spectrum.information_spectrum` (yığın sonsalı) | Lean'de ispatlı; sayısal sınandı |
| KI-2 | `LunarSpec.gain_information_form` | `K = (P⁻¹ + Hᵀ R⁻¹ H)⁻¹ Hᵀ R⁻¹` | bilgi biçimindeki kazanç | Lean'de ispatlı; sayısal sınandı |
| KR-1 | `LunarSpec.riccati_fixedPoint_unique` | Skaler varyans özyinelemesinin negatif olmayan sabit noktası tektir | (kodda karşılık yok; skaler model) | Lean'de ispatlı; sayısal sınandı |
| KR-2 | `LunarSpec.riccati_tendsto` | Pozitif sabit nokta vardır ve her `p₀ ≥ 0` ona yakınsar | (kodda karşılık yok; skaler model) | Lean'de ispatlı; sayısal sınandı |

## Notlar

- KJ-1, simetri hipotezlerini (`Pᵀ = P`, `Rᵀ = R`) kullanmadan da geçerlidir. KJ-2, `S` tersinirliğini
  kullanmaz. Lean'de tekil `S` için ters 0'dır, bu yüzden `K = 0` olur. Dondurulmuş ifadeler bu hipotezleri
  korur.
- KJ-3, `ekf_update` neden Joseph biçimini kullandığının gerekçesidir. Kazanç yuvarlama nedeniyle en iyi
  değerden saparsa standart biçim pozitif yarı tanımlılığı kaybedebilir, Joseph biçimi kaybetmez.
- KI-1, M8'in `information_spectrum` sonsalını Kalman güncellemesine bağlar: aynı öncül ve aynı ölçümlerle
  yığın çözüm ile tek adım Kalman güncellemesi aynı kovaryansı verir.
- KR, durağan durum Kalman varyansının her `a` için (kararsız dinamik dahil) var ve tek olduğunu gösterir.
  Koşullar: `q > 0`, `r > 0`, `h ≠ 0`.

## Kaynaklar

- Tapley, Schutz & Born 2004 (`tapley2004sod`): Kalman güncellemesi, Joseph biçimi, bilgi biçimi; bölüm numarası doğrulanmadı.
- Golub & Van Loan 2013 (`golub2013`): matris tersi (Woodbury) özdeşliği.
- Anderson & Moore 1979, *Optimal Filtering* (`anderson1979`): Riccati özyinelemesi; bölüm numarası doğrulanmadı.
