# Paracetamol Multi-Scale PK/PD & Cellular Mechanism Simulator — Project Plan

## 1. Muallif va Kontekst
- **Muallif:** Ma'ripov Aziz Maxsud o'g'li (Toshkent farmatsevtika instituti, Bakalavr, FI-509A, 2022–2027)
- **Birinchi maqsadli muddat:** **2027-yil 15-yanvar** (*Stipendium Hungaricum*), keyin **2027-yil 1-fevral** (*Erasmus Mundus BIOPHAM*) va **10–20-fevral** (*Türkiye Bursları*).
- **Tillar:** **English + O'zbek (EN / UZ)** bir tugmada almashadigan interfeys va hujjatlar.
- **Manba hujjatlar:** `./telegram_files/` papkasida saqlangan (konsepsiya, stipendiyalar tahlili v2, 50 grant trekeri, CV/SOP shablonlari).

## 2. Maqsadlar Iyerarxiyasi (3 Bosqichli Vizyon)
1. **1-kichik qadam (Hozirgi Grant MVP — 15-yanvargacha):**
   - **Paratsetamol (Acetaminophen)** misolida organizm darajasidagi **PK (ADME)** + nishon hujayra darajasidagi **PD va gepatotoksiklik mexanizmi**ni modellashtiruvchi va vizual ko'rsatuvchi yengil ilmiy simulyator.
2. **1-kichik loyiha (3–12 oy):**
   - Universitet talabalari uchun ko'p dorili interaktiv inson tanasi va hujayra mexanizmlari ta'lim simulyatori (stsenariylar, testlar, o'qituvchi paneli).
3. **Uzoq muddatli asosiy maqsad (MSc → PhD → R&D Digital Twin):**
   - Klinik oldi va klinik sinov xarajatlarini kamaytiruvchi, hujayra darajasidagi AI modellari (masalan, Google DeepMind **CellGemma-E4B**) hamda tibbiy diagnostika apparaturalari/sensorlar bilan integratsiyalashgan shifokorlar va farmatsevtik sanoat uchun **In Silico PK/PD platforma**.

## 3. Texnik Cheklovlar va Tanlangan Arxitektura
- **Kompyuter resursi:** Intel Pentium N3710 (4 yadro), **3.7 GiB RAM** (~1.1 GiB bo'sh), Python 3.12.3, Git 2.43.
- **Qoida:** Og'ir fon serverlari (`Streamlit`, `Vite/Webpack dev server`) ishlatilmaydi (`0 MB` fon RAM).
- **2 qatlamli "Ikkilik" yechim:**
  1. **`core/` + `tests/` (Ilmiy Python 3.12 yadrosi):**
     - Tashqi og'ir kutubxonalarsiz (`math`, `dataclasses`, `json`, `unittest`) RK4 differensial tenglamalar yechuvchisi + analitik 1-kompartment PK tekshiruvi.
     - Adabiyot manbalari bilan validatsiya (*Prescott 1980; Forrest et al. 1982; Rumack-Matthew nomogrammasi; Mason/gepatotsit GSH-NAPQI kinetikasi*).
  2. **`docs/` yoki `web/` (Nol-serverli Interaktiv Veb-Simulyator — GitHub Pages tayyor):**
     - Toza HTML5 + CSS3 + Vanilla JS (SVG/Canvas grafiklar va sxemalar, ~0 MB qo'shimcha yuklama, oflayn va GitHub Pages da to'g'ridan-to'g'ri ochiladi).
     - **3 masshtabli ko'rinish:**
       - **Organizm (ADME):** Og'iz → Oshqozon-ichak → Plazma → Jigar / Buyrak oqimi + `C(t)` egri chizig'i (terapevtik oyna 10–20 mg/L, Rumack-Matthew toksiklik chizig'i, $C_{max}$, $T_{max}$, $t_{1/2}$, $AUC$).
       - **Hujayra darajasi (PD & Toksikologiya):** MNTda `COX/PGHS` ingibitsiyasi ($E_{max}$ / Hill tenglamasi → analgetik/antipiretik effekt %) + Gepatotsitda `Glukuronidatsiya (55%) / Sulfatatsiya (30%)` to'yinishi, `CYP2E1 → NAPQI` hosil bo'lishi, **Glutation (GSH %)** kamayishi (<30% kritik chegara) va **N-atsetilsistein (NAC)** antidoti orqali GSH tiklanishi.
       - **Klinik stsenariylar (Presets):**
         1. *Standard Therapeutic Adult* (500–1000 mg q6h)
         2. *Acute Overdose* (10–15 g bir martalik — GSH tugashi va gepatotoksiklik)
         3. *High-Risk Hepatocyte* (CYP2E1 induksiyasi / past boshlang'ich GSH — malnutritsiya yoki surunkali alkogol)
         4. *Timely vs Delayed NAC Antidote Rescue* (8 soat ichida vs kechikib berilgan NAC)
     - **Qo'shimcha:** EN/UZ til tugmasi, eksperiment xulosasini eksport/chop etish, hamda *"Multi-Scale Roadmap (PK → CellGemma AI → Medical Sensors)"* arxitektura bloki.

## 4. Bajarish Bosqichlari (Yangi chat uchun)
- [x] **1-qadam:** `core/paracetamol_model.py` va `tests/test_paracetamol_model.py` yozish hamda barcha PK/PD/GSH testlarini o'tkazish.
- [x] **2-qadam:** Interaktiv veb-simulyatorni (`docs/index.html`, `docs/styles.css`, `docs/simulator.js` + ildiz `index.html`) EN/UZ tillarida, PK/PD/GSH grafiklari va tana + gepatotsit vizual mexanizmi bilan qurish.
- [x] **3-qadam:** Ilmiy `README.md` (tenglamalar, adabiyotlar, arxitektura va Digital Twin/CellGemma roadmap) yozish va brauzerda tekshirish.
- [x] **4-qadam:** CV va SOP shablonlariga simulyator loyihasi tavsifi va GitHub/Live Demo havolasini qo'shish (`application_docs/`).
