# Spaceflight-Induced Gene Expression Changes: A Transcriptomic Analysis of NASA OSDR Data

**ISS’de mikrogravite altında uyarılan insan T hücrelerinde erken yanıt daha zayıf görünüyor.** 18.139 genin 12’sinde ifade daha düşük bulundu (BH FDR < 0,05). Aynı eşiği geçen artış yoktu. Bu sonuç, 90 dakikalık hücresel yanıtla sınırlıdır.

## Deney ve karşılaştırma

[NASA OSD-13](https://osdr.nasa.gov/bio/repo/data/studies/OSD-13) · [GSE38836](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38836) · Affymetrix HG-U133 Plus 2.0 mikroarray

ConA ve anti-CD28 ile uyarılmış üç mikrogravite örneği (GSM950590–592) ve aynı anda ISS santrifüjünde 1 g uygulanan üç örnek (GSM950593–595) karşılaştırıldı. Ortak uçuş ortamı radyasyon gibi karıştırıcıları azaltır. Santrifüj etkisi ayrı ölçülemez. Uyarılmamış üç örnek dışlandı. Uyarılmamış 1 g kolu olmadığından yerçekimi ile uyarım etkileşimi hesaplanamaz.

[Örnek tablosunda](data/samples.csv) donör kimliği yok. NASA özetinde dört donör geçse de grup başına üç dizi mevcut. Tekrar numaraları donör eşleşmesi sayılmadı. Bağımsızlık varsayımı ve küçük örneklem belirsizlik yaratır.

## Gen düzeyindeki bulgular

| Gen | log₂FC (µg − 1 g) | BH FDR | Biyolojik bağlam |
|---|---:|---:|---|
| NR4A3 | −3,41 | 0,0071 | Erken transkripsiyon yanıtı |
| EGR3 | −3,09 | 0,0071 | T hücresi uyarımına yanıt |
| IL3 | −1,59 | 0,0156 | Sitokin transkripti |
| MYC | −1,91 | 0,0420 | Büyüme ve metabolik uyum |
| IRF4 | −1,61 | 0,0450 | Lenfosit aktivasyonu |

NR4A3 sinyali 1 g düzeyinin yaklaşık %9’u, EGR3 ise %12’siydi. NR4A1 ve NR4A2 de aynı yönde değişti. Bu örüntü erken yanıtın gecikmesiyle de, genliğinin azalmasıyla da uyumludur. Tek zaman noktası bu açıklamaları ayıramaz. Protein salınımı veya klinik bağışıklık ölçülmedi.

![PCA](results/pca.png)

İlk iki bileşen varyansın %63,4’ünü açıklar. PC2 boyunca bir eğilim olsa da farklı gruplardan iki örnek birbirine yakındır. PCA tüm genlerde merkezleme sonrası, ölçekleme yapılmadan hesaplandı.

![Volcano](results/volcano.png)

Dikey eksen ham p değerini, renk çoklu test düzeltmesini gösterir.

![Isı haritası](results/heatmap.png)

Satırlar aynı karşılaştırmayla seçilmiş 12 gendir. Isı haritası bağımsız doğrulama sağlamaz. Mavi, genin altı örnekteki ortalamasının altını gösterir.

## Altı Hallmark gen kümesi

| Küme | Eşleşme | Ortalama z farkı | BH FDR |
|---|---:|---:|---:|
| TNFα / NF-κB | 187/200 | −0,70 | 0,15 |
| IL-2 / STAT5 | 183/199 | −0,42 | 0,15 |
| İnflamatuvar yanıt | 190/200 | −0,20 | 0,20 |
| DNA onarımı | 129/150 | −0,54 | 0,15 |
| p53 | 186/200 | −0,43 | 0,15 |
| Reaktif oksijen türleri | 40/49 | −0,32 | 0,20 |

En büyük standartlaştırılmış düşüş TNFα/NF-κB kümesindeydi. Altı kümenin hiçbiri anlamlılık eşiğini geçmedi. DNA onarımı ve p53 transkriptlerinden DNA kırığı miktarı, oksidatif yanıt genlerinden serbest radikal düzeyi çıkarılamaz.

Her gen altı örnek boyunca standartlaştırıldı. Küme üyelerinin örnek başına ortalama z skorları için 20 olası grup atamasının tümü denendi. İki yönlü testte ters atama aynı mutlak farkı verir. Bu yüzden en küçük p 2/20 = 0,10’dur. Bulgular keşifseldir.

## Yeniden çalıştırma

Python 3.12 ve curl ile OSD-13 dizininde çalıştırın.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python analysis.py
```

Kod NASA’nın normalize log₂ prob matrisi ile [MSigDB Hallmark 2024.1.Hs](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#H) dosyasını indirir ve girdilerin SHA-256 değerlerini doğrular. Ham CEL dosyaları yeniden işlenmedi. Tek Ensembl eşleşmeli, sembolü bulunan problardan her sembol için altı örnekte ortalama sinyali en yüksek olan seçildi.

[Smyth 2004](https://doi.org/10.2202/1544-6115.1027) yaklaşımıyla ortak varyans önseli log varyans momentlerinden kestirildi. İki yönlü ampirik Bayes moderasyonlu t testi Python’da uygulandı (artık serbestlik derecesi 4, önsel 2,93). Genler ve kümeler ayrı ayrı Benjamini–Hochberg düzeltmesine girdi. NASA özetindeki 47 gen farklı bir analizden gelir. Prob seçimi, model ve karar eşikleri sonuçları değiştirebilir.

[Tüm genler](results/genes.csv) · [Yolak testleri](results/pathways.csv) · [PCA koordinatları](results/pca.csv)
