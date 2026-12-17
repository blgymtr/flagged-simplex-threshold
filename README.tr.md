# Bayraklı düzenli simpleksin projektif simülasyon eşiği

[English](README.md)

Open Quantum Problems kataloğundaki [N22](https://openquantumproblems.com/p/N22) problemiyle ilgili. N22'yi çözmüyor ve bilinen sınırlarını iyileştirmiyor. Yalnız bir ölçüm ailesinin eşiğini her boyutta tam olarak veriyor.

**Teorem.** $`\mathbb C^{d+1}=\mathbb C^d\oplus\mathbb C f`$ olsun, $`x_1,\dots,x_{d+1}`$ de $`\mathbb C^d`$ içinde gerçel bir düzenli simpleks. $`E_i=\frac d{d+1}|x_i\rangle\langle x_i|`$, $`E_f=|f\rangle\langle f|`$ ölçümü için, $`vE+(1-v)\operatorname{Tr}(E)\,I/(d+1)`$ ölçümünün yeniden etiketlenmiş projektif ölçümlerin karışımı olduğu en büyük $`v`$:
```math
v^{\ast}=\frac{(d+1)s^2-1}{d},\qquad s=\frac{(d-1)\sqrt{d+1}}{d\sqrt d-1}\qquad(d\ge2).
```
Toplam boyut 3, 4, 5 için $`0.846038`$, $`0.878258`$, $`0.897959`$.

## Önceki çalışmalar

- $`d=2`$ durumu (bayraklı qubit trine): N22 [#67](https://github.com/jpbruneton/open_quantum_problems/issues/67) ve sparklesviii23/solved-conjectures.
- Bayraksız simpleksin eşiği ve $`\sqrt G`$ + Schur tekniği: sparklesviii23/solved-conjectures, `proofs/15-SIMPLEX-AND-DUAL-REDUCTION.md`. Buradaki üst sınır bu tekniğin bayraklı hâle uyarlanması.
- Bayraklı SIC'ler: Cobucci ve ark., [arXiv:2508.03652](https://arxiv.org/abs/2508.03652). Toplam boyut 4'te bayraklı Hesse değeri $`0.78233`$, bizim $`0.878`$'den küçük.

## İçerik

- `PROOF.md`: tam ispat (İngilizce).
- `scripts/`: sayısal kontroller. Ayrıntılar İngilizce README'de.

Gereksinim: Python 3 ile `numpy`, `scipy` ve `mpmath`.

## Durum

Hakem incelemesinden geçmedi. Yapım ve üst sınır, yazarın yönettiği yapay zekâ ajanlarınca bulundu. Claude (Anthropic) her adımı denetledi, gerekçesiz kalan adımları tamamladı, sayısal kontrolleri ve bu metni yazdı.

## Lisans

Kod: MIT. Metin: CC BY 4.0.
