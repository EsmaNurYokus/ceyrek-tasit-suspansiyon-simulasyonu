# Çeyrek Taşıt Süspansiyon Simülasyonu

Kontrol Teorisi dersi dönem ödevi. Bir aracın tek tekerleğine ait süspansiyon sistemi, doğrusal ve zamanla değişmeyen (LTI) bir durum uzayı modeli olarak kurulmuş ve Euler ileri sonlu-farklar yöntemiyle simüle edilmiştir. İncelenen durum, aracın 5 cm yüksekliğinde bir basamağa çıkmasıdır.

Modelin çıkarılışı, kodun açıklaması ve yorumlar raporda: [Kontrol_Teorisi_Donem_Odevi.pdf](Kontrol_Teorisi_Donem_Odevi.pdf)

## Çalıştırma

```bash
pip install -r requirements.txt
python suspansiyon.py
```

Sayısal sonuçlar ekrana yazılır, grafikler `sekil1.png` ve `sekil2.png` olarak kaydedilir.

## Sonuçlar

![Basamak cevabı](sekil1.png)

| Büyüklük | Değer |
|---|---|
| Aşım | %46,6 |
| Yerleşme süresi (%2) | 1,83 s |
| En büyük gövde ivmesi | 12,87 m/s² |
| Analitik çözüme göre en büyük konum hatası (Δt = 0,5 ms) | 0,115 mm |
| Euler yöntemi için kararlılık sınırı | Δt < 7,65 ms |

Sert amortisör salınımı azaltır ama ilk darbede gövde ivmesini artırır:

![Amortisörün etkisi](sekil2.png)

Parametreler bir binek otomobil için makul büyüklükte seçilmiştir, belirli bir araca ait değildir.
