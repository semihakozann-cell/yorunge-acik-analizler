# Salda Gölü’nde su ve dip tortusu eşleşmesi

**Su örneğinin DNA profili, aynı konumdan alınan dip tortusuna diğer konumların tortularından daha mı çok benziyor?** Bu pilot analizde altı konumun yalnızca birinde (YG6/7) en yakın eşleşme aynı konumdaydı. Tesadüfi eşleştirmede de ortalama bir doğru eşleşme beklenir.

[Google Colab’da aç](https://colab.research.google.com/github/semihakozann-cell/yorunge-acik-analizler/blob/main/Salda/Salda_Su_Tortu_Pilotu.ipynb) · [Çıktılarıyla birlikte defteri incele](Salda_Su_Tortu_Pilotu.ipynb) · [Grafiği aç](results/Salda_Su_Tortu_Eslesmesi.png)

![Altı su örneğinin tortulara benzerlik sıraları ve 720 olası eşleştirmedeki ortalama uzaklıkların dağılımı](results/Salda_Su_Tortu_Eslesmesi.png)

## Veri ve yöntem

Ağustos 2021’de alınan örneklerden [PRJNA1185773](https://www.ebi.ac.uk/ena/browser/view/PRJNA1185773) arşivindeki 14 dizileme kaydını kullandık. Yedi su–tortu çiftinden YG6 ve YG7 aynı koordinatla kaydedildiği için bu iki noktanın profillerini her örnek türünde eşit ağırlıkla birleştirdik. Böylece altı konumu karşılaştırdık.

Her profilde yedi bazlık DNA parçalarının (7-mer) göreli sıklıklarını hesapladık. Bray–Curtis uzaklığı küçüldükçe profillerin benzerliği artıyor. Ortalama uzaklık aynı konumdaki çiftlerde **0,5112**, farklı konumlardaki çiftlerde **0,5018** çıktı. Tortu etiketlerinin 720 olası sıralamasından 584’ü gözlenen kadar veya daha düşük ortalama uzaklık verdi (tek yönlü permütasyon testi, **p = 0,811**). Bu test ortalama uzaklığı değerlendiriyor. En yakın eşleşme sayısı ayrı bir betimleyici ölçü.

## Saha için anlamı

Bu verilerle su profilinden aynı noktadaki dip tortusunu güvenilir biçimde eşleştiremedik. Saha kayıtlarında iki örnek türünü ayrı izlemek ve yalnızca sudan veri varsa tortuyu ölçülmemiş olarak göstermek uygun olur.

168.841 ham okumanın 13.531’i seçilen kalite filtrelerinden geçti. Kayadibi su örneğinde yalnızca 47 okuma kaldı. Sonuç tek bir örnekleme dönemine ve seçilen yönteme bağlı. Tür veya işlev ataması yapılmadı. Sonraki adım, örnek eşleşmelerini saha çizelgesiyle doğrulayıp karşılaştırmayı bağımsız bir örnekleme döneminde tekrarlamak.

## Yeniden çalıştırma

Defterde hesaplanmış çıktılar hazır. Yeniden hesaplamak için Colab’da **Çalışma zamanı → Tümünü çalıştır** seçeneğini kullanın. İlk çalıştırmada yaklaşık 100 MB veri ENA’dan indirilir ve dosya özetleri denetlenir. Ham okumalar arşivde tutulur.

Bu çalışma, [Doymus ve arkadaşlarının yayımladığı veriler](https://doi.org/10.1016/j.ecohyd.2026.100748) üzerinde keşif amaçlı bir yeniden analizdir.
