// Builds the Cell Painting 4T1 deck as a .pptx.
// Numbers come from results/warmup/summary.csv, results/main/structure_summary.csv,
// results/main/main_summary.json and results/bonus/feature_summary.csv.
const pptxgen = require("pptxgenjs");
const path = require("path");

const THEME = {
  name: "Cell Painting 4T1",
  headFontFace: "Cambria",
  bodyFontFace: "Calibri",
  colors: {
    dk1: "16222E", lt1: "FFFFFF",
    dk2: "2F4254", lt2: "F2F4F0",
    accent1: "1F6F5C", accent2: "C2663A", accent3: "7A8CA3",
    accent4: "16222E", accent5: "4A5568", accent6: "5FBFA8",
    hlink: "1F6F5C", folHlink: "7A8CA3",
  },
};

const INK = "16222E", BODY = "4A5568", TEAL = "1F6F5C", ORANGE = "C2663A",
      SLATE = "7A8CA3", LINE = "D5D9D2", MUTED = "6A7179", DARK = "16222E",
      TILE = "1E2D3B", TILEB = "2F4254", ICE = "BFD8D5", MINT = "5FBFA8",
      SOFT = "F2F4F0";

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";               // 13.3 x 7.5 in
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "Cell Painting 4T1: фенотипове профілювання чотирьох сполук";
pres.author = "Команда Enamine Biology";
pres.subject = "Winter Omics Hackathon";

const M = 0.55, W = 13.3 - 2 * M;          // content width 12.2
const TOP = 1.22;                          // top of the content band
const RX = 8.35, RW = 4.4;                 // right-hand commentary column

// ---------------------------------------------------------------- layouts
pres.defineSlideMaster({
  title: "TITLE_DARK",
  background: { color: DARK },
  objects: [
    { placeholder: { options: { name: "eyebrow", type: "body", x: M, y: 0.75, w: W, h: 0.34,
        fontSize: 14, bold: true, charSpacing: 2, color: MINT }, text: "" } },
    { placeholder: { options: { name: "title", type: "title", x: M, y: 1.18, w: 11.6, h: 1.9,
        fontSize: 42, bold: true, color: "FFFFFF", valign: "top" }, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: M, y: 3.15, w: 10.6, h: 1.5,
        fontSize: 16, color: ICE, valign: "top" }, text: "" } },
  ],
});

pres.defineSlideMaster({
  title: "CONTENT",
  background: { color: "FFFFFF" },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: M, y: 0.42, w: W, h: 0.66,
        fontSize: 30, bold: true, color: INK, valign: "middle" }, text: "" } },
    { text: { text: "Winter Omics Hackathon · Enamine Biology · Cell Painting 4T1",
        options: { x: M, y: 7.0, w: 10.2, h: 0.28, fontSize: 10, color: MUTED, isTextBox: true, margin: 0 } } },
  ],
  slideNumber: { x: 12.5, y: 7.0, w: 0.5, h: 0.28, fontSize: 10, color: MUTED, align: "right" },
});

// ---------------------------------------------------------------- helpers
const bullet = (s, x, y, color) => s.addShape(pres.ShapeType.ellipse,
  { x, y: y + 0.055, w: 0.13, h: 0.13, fill: { color: color || TEAL }, line: { color: color || TEAL, width: 0 } });

// A header + paragraph block carrying the deck's dot motif.
function block(s, { x, y, w, head, text, color, h, fs }) {
  bullet(s, x, y, color);
  s.addText(head, { x: x + 0.22, y, w: w - 0.22, h: 0.3, fontSize: 15, bold: true,
    color: INK, isTextBox: true, margin: 0, valign: "top" });
  s.addText(text, { x, y: y + 0.34, w, h: h || 1.5, fontSize: fs || 14, color: BODY,
    isTextBox: true, margin: 0, valign: "top", lineSpacingMultiple: 1.12 });
}

// A numbered step card for the experiment scheme.
function stepCard(s, { x, y, w, h, n, head, text }) {
  s.addShape(pres.ShapeType.roundRect, { x, y, w, h, rectRadius: 0.07,
    fill: { color: "FFFFFF" }, line: { color: LINE, width: 1 }, objectName: "step" + n });
  s.addShape(pres.ShapeType.ellipse, { x: x + 0.2, y: y + 0.18, w: 0.32, h: 0.32,
    fill: { color: TEAL }, line: { color: TEAL, width: 0 } });
  s.addText(String(n), { x: x + 0.2, y: y + 0.18, w: 0.32, h: 0.32, fontSize: 13, bold: true,
    color: "FFFFFF", align: "center", valign: "middle", isTextBox: true, margin: 0 });
  s.addText(head, { x: x + 0.2, y: y + 0.58, w: w - 0.4, h: 0.28, fontSize: 15, bold: true,
    color: INK, isTextBox: true, margin: 0, valign: "top" });
  s.addText(text, { x: x + 0.2, y: y + 0.88, w: w - 0.4, h: h - 1.0, fontSize: 12, color: BODY,
    isTextBox: true, margin: 0, valign: "top", lineSpacingMultiple: 1.12 });
}

// Colour bins for the 13 x 9 heat map. Values are mean |z| within a group.
function heatCell(v) {
  if (v < 1)   return ["F7F6F2", INK];
  if (v < 2.5) return ["EFE3D6", INK];
  if (v < 5)   return ["E6C6A4", INK];
  if (v < 7.5) return ["D9A170", INK];
  if (v < 10)  return ["C77C42", "FFFFFF"];
  if (v < 13)  return ["A95B2B", "FFFFFF"];
  return ["7E3A1C", "FFFFFF"];
}

function caption(s, x, y, w, text) {
  s.addText(text, { x, y, w, h: 0.3, fontSize: 11, italic: true, color: MUTED,
    isTextBox: true, margin: 0 });
}

const hair = [{ type: "none" }, { type: "none" },
              { type: "solid", color: LINE, pt: 0.5 }, { type: "none" }];
const headBorder = [{ type: "none" }, { type: "none" },
                    { type: "solid", color: INK, pt: 1 }, { type: "none" }];
const headRow = (cells, leftCols) => cells.map((t, i) => ({
  text: t,
  options: { bold: true, color: INK, fontSize: 13,
             align: i < (leftCols === undefined ? 1 : leftCols) ? "left" : "right",
             fill: { color: SOFT }, border: headBorder },
}));
const row = (cells, colors, leftCols) => cells.map((t, i) => ({
  text: String(t),
  options: { fontSize: 14, align: i < (leftCols === undefined ? 1 : leftCols) ? "left" : "right",
             color: (colors && colors[i]) || INK,
             bold: !!(colors && colors[i] && colors[i] !== INK),
             border: hair },
}));

// ======================================================= 1. cover
pres.addSection({ title: "Вступ" });
const s1 = pres.addSlide({ masterName: "TITLE_DARK", sectionTitle: "Вступ" });
s1.addText("WINTER OMICS HACKATHON · ENAMINE BIOLOGY", { placeholder: "eyebrow" });
s1.addText("Cell Painting 4T1:\nщо роблять чотири сполуки", { placeholder: "title" });
s1.addText(
  "Усі чотири змінюють морфологію клітин. Але на найнижчій концентрації три з чотирьох " +
  "не відрізняються від даних, у яких ефекту немає за побудовою — і ми це показуємо " +
  "числом, а не словом.", { placeholder: "body" });

const tiles = [
  ["52", "лунки, по 4 технічні повтори на умову"],
  ["238 → 108", "ознак лишилося після трьох фільтрів"],
  ["13", "умов разом із контролем DMSO"],
  ["9 з 13", "умов із відтворюваним сигналом (медіанна r ≥ 0,8)"],
];
tiles.forEach(([n, c], i) => {
  const x = M + i * 3.07;
  s1.addShape(pres.ShapeType.roundRect, { x, y: 5.05, w: 2.85, h: 1.62, rectRadius: 0.08,
    fill: { color: TILE }, line: { color: TILEB, width: 1 }, objectName: "tile" + (i + 1) });
  s1.addText(n, { x: x + 0.22, y: 5.22, w: 2.45, h: 0.52, fontSize: 26, bold: true,
    color: "FFFFFF", isTextBox: true, margin: 0, valign: "middle" });
  s1.addText(c, { x: x + 0.22, y: 5.78, w: 2.45, h: 0.78, fontSize: 12, color: ICE,
    isTextBox: true, margin: 0, valign: "top", lineSpacingMultiple: 1.1 });
});
s1.addNotes(
  "52 лунки, 4 сполуки у трьох концентраціях, контроль DMSO, понад 230 ознак на лунку.\n\n" +
  "Коротка відповідь: усі чотири сполуки працюють, але не на всіх дозах. На EC20 три з " +
  "чотирьох не відрізняються від шуму — і це ми виміряли, а не припустили.\n\n" +
  "Чотири лунки на умову — головне обмеження всієї роботи, далі буде видно чому.\n\n" +
  "Структура виступу: спершу схема статистичного методу, далі міра й поріг, доза, " +
  "карта структур, потім бонусна сполука X — три слайди.");

// ============================================= 2. the statistical experiment
pres.addSection({ title: "Схема методу" });
const sX = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Схема методу" });
sX.addText("Схема статистичного експерименту", { placeholder: "title" });

// The design in one line: what is compared with what, and what sets the scale.
sX.addShape(pres.ShapeType.roundRect, { x: M, y: 1.16, w: 12.2, h: 0.78, rectRadius: 0.06,
  fill: { color: SOFT }, line: { color: LINE, width: 1 }, objectName: "designCard" });
sX.addText([
  { text: "Дизайн: ", options: { bold: true, color: INK } },
  { text: "13 умов по 4 повтори = 52 лунки. Умова — це «сполука плюс концентрація». " +
          "Контроль DMSO (4 лунки) задає і нуль, і масштаб: кожне число далі вимірюється " +
          "в розкидах контролю, а не в мікронах чи одиницях яскравості.",
    options: { color: BODY } },
], { x: M + 0.22, y: 1.30, w: 11.75, h: 0.52, fontSize: 13, isTextBox: true, margin: 0,
     valign: "top", lineSpacingMultiple: 1.12 });

// The five steps from raw numbers to one testable number per condition.
const steps = [
  [1, "Відбір ознак", "238 → 108. Геть ознаки без розкиду, з тихим контролем і дублі (|r| > 0,95)."],
  [2, "Нормалізація", "z = (x − середнє контролю) ÷ SD контролю. Усі ознаки в одній шкалі."],
  [3, "Профіль умови", "Медіана z по 4 лунках. Медіана, а не середнє: одна лунка не керує."],
  [4, "Сила ефекту", "RMS профілю — одне число на умову. Напрямок зміни тут не важливий."],
  [5, "Поріг", "Той самий код на даних без ефекту, 1000 разів. Вище 3,4 — не шум."],
];
steps.forEach(([n, head, text], i) => {
  const x = M + i * 2.49;
  stepCard(sX, { x, y: 2.02, w: 2.25, h: 1.90, n, head, text });
  if (i < 4) {
    sX.addText("→", { x: x + 2.25, y: 2.77, w: 0.24, h: 0.4, fontSize: 18, color: SLATE,
      align: "center", valign: "middle", isTextBox: true, margin: 0 });
  }
});

// What each check actually asks.
block(sX, { x: M, y: 4.10, w: 3.9, color: TEAL, h: 0.92, fs: 13,
  head: "Чи можна вірити числу",
  text: "Чотири лунки однієї умови мають бути схожі між собою: медіанна попарна " +
        "кореляція r ≥ 0,8. Інакше число є, а довіри до нього немає." });
block(sX, { x: M + 4.15, y: 4.10, w: 3.9, color: ORANGE, h: 0.92, fs: 13,
  head: "Чи різні дві сполуки",
  text: "Відстань між профілями ділимо на власний розкид їхніх повторів. " +
        "Більше за 1 — різні. Сигнал міряємо його ж шумом." });
block(sX, { x: M + 8.30, y: 4.10, w: 3.9, color: SLATE, h: 0.92, fs: 13,
  head: "Поправки на самих себе",
  text: "Пар шістдесят шість, тож рахуємо сімейну ймовірність. І пам'ятаємо, що SD " +
        "із чотирьох лунок завищує z приблизно вдвічі." });

sX.addShape(pres.ShapeType.roundRect, { x: M, y: 5.45, w: 12.2, h: 1.15, rectRadius: 0.06,
  fill: { color: "FFFFFF" }, line: { color: LINE, width: 1 }, objectName: "limitsCard" });
sX.addText([
  { text: "Чого цей дизайн не може. ", options: { bold: true, color: INK } },
  { text: "Чотири повтори — це одна культура, розлита в чотири сусідні лунки, тому висновок " +
          "стосується цього планшета, а не «сполуки взагалі». SD, оцінена з чотирьох лунок, має " +
          "лише три ступені свободи, тож уся шкала z завищена приблизно вдвічі: порівнювати умови " +
          "між собою можна, називати «z = 11» справжнім розміром зміни — ні.",
    options: { color: BODY } },
], { x: M + 0.22, y: 5.60, w: 11.75, h: 0.88, fontSize: 13, isTextBox: true, margin: 0,
     valign: "top", lineSpacingMultiple: 1.12 });

sX.addNotes(
  "Цей слайд — про метод, а не про лабораторію. Усе, що буде далі, зроблено цими пʼятьма кроками.\n\n" +
  "Головна думка дизайну: контроль DMSO задає і нуль, і масштаб. Ми ніде не кажемо «площа " +
  "виросла на стільки-то мікронів» — ми кажемо «на стільки розкидів контролю».\n\n" +
  "Крок 1: фільтри рахуються по всіх 52 лунках одразу, не по контролю окремо — інакше вибір " +
  "ознак підглядав би у відповідь.\n\n" +
  "Крок 3: медіана замість середнього — це захист від однієї дивної лунки. Далі побачите, " +
  "що в Cmpd 2 на EC20 така лунка справді є.\n\n" +
  "Крок 5 — найважливіший. Поріг ми не взяли з підручника: прогнали власний код на даних, " +
  "де ефекту свідомо немає, і подивилися, що він видає. Деталі на наступному слайді.\n\n" +
  "Якщо спитають про три ступені свободи: SD із чотирьох лунок сама по собі випадкова, " +
  "і в середньому вона занижена, тому z завищений. Виправити це чотирма лунками не можна — " +
  "можна тільки чесно сказати.");

// ======================================================= 3. measure + threshold
pres.addSection({ title: "Міра і поріг" });
const s2 = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Міра і поріг" });
s2.addText("Міра ефекту — і перевірка самої міри", { placeholder: "title" });

const warm = [
  ["DMSO (контроль)", "100", "0,22", "−0,38", "контроль", MUTED],
  ["Piperine EC20", "109", "2,13", "0,64", "немає", ORANGE],
  ["Piperine EC50", "88", "6,15", "0,95", "сигнал", TEAL],
  ["Piperine EC90", "68", "13,01", "0,96", "сигнал", TEAL],
  ["Cmpd 1 EC20", "97", "1,30", "0,09", "немає", ORANGE],
  ["Cmpd 1 EC50", "89", "5,76", "0,90", "сигнал", TEAL],
  ["Cmpd 1 EC90", "40", "11,12", "0,98", "сигнал", TEAL],
  ["Cmpd 2 EC20", "67", "6,81", "0,62", "нестійкий", ORANGE],
  ["Cmpd 2 EC50", "45", "8,51", "0,97", "сигнал", TEAL],
  ["Cmpd 2 EC90", "13", "17,70", "0,98", "сигнал", TEAL],
  ["Cmpd 3 EC20", "95", "2,01", "0,75", "немає", ORANGE],
  ["Cmpd 3 EC50", "46", "12,34", "0,83", "сигнал", TEAL],
  ["Cmpd 3 EC90", "32", "7,51", "0,94", "сигнал", TEAL],
];
s2.addTable(
  [headRow(["Умова", "% DMSO", "RMS z", "мед. r", "висновок"])].concat(
    warm.map((r) => row(r.slice(0, 5), [INK, INK, INK, INK, r[5]]))),
  { x: M, y: TOP, w: 7.5, colW: [2.6, 1.15, 1.05, 1.15, 1.55], rowH: 0.345,
    valign: "middle", margin: [2, 6, 2, 6], objectName: "warmupTable" });
caption(s2, M, 6.42, 7.5,
  "«Нестійкий» — RMS вище порога, але повтори не узгоджені (r < 0,8) і одна лунка з чотирьох керує результатом.");

block(s2, { x: RX, y: TOP, w: RW, head: "Чому саме RMS",
  text: "Корінь із середнього квадрата z по всіх 108 ознаках. Не залежить від знаку зміни, " +
        "не виділяє жодної ознаки окремо і зростає тоді, коли багато ознак зсунулися потроху." });
block(s2, { x: RX, y: TOP + 1.85, w: RW, head: "Поріг — із даних без ефекту", color: ORANGE,
  text: "Той самий конвеєр на реальних залишках, перемішаних у фейкові умови, 1000 прогонів. " +
        "Найбільша з 12 умов набирає RMS 3,4 у 5 % випадків і 5,1 у 1 %. Умова зовсім без ефекту дає не 0, а ≈1,0." });
block(s2, { x: RX, y: TOP + 3.85, w: RW, head: "Поправка на чотири лунки", color: SLATE,
  text: "SD оцінена з чотирьох контрольних лунок має 3 ступені свободи: E[σ²/s²] = 3. " +
        "Показаний RMS завищує справжній зсув приблизно вдвічі. «RMS 17,7» — це не «17,7 справжніх SD»." });
s2.addNotes(
  "Міра одна: RMS z-профілю. Байдуже, ознака зросла чи впала; усім ознакам рівна вага; " +
  "зростає й тоді, коли багато ознак зсунулися потроху.\n\n" +
  "Але вона завжди додатна, тож на чистому шумі теж щось покаже. Тому ми взяли реальні " +
  "залишки (лунка мінус середнє своєї умови), перемішали їх у фейкові умови й прогнали той " +
  "самий код 1000 разів. Поріг: 3,4 (p<0,05) і 5,1 (p<0,01).\n\n" +
  "Cmpd 2 EC20: RMS 6,8 вище порога, але r = 0,62 і майже весь ефект дає лунка O3 " +
  "(RMS 17,3 проти 6,8 по умові). Тому «нестійкий», а не «сигнал».\n\n" +
  "Наприкінці — про завищення вдвічі. Це властивість дизайну з 4 повторами, не наш недогляд.");

// ======================================================= 4. dose
pres.addSection({ title: "Доза" });
const s3 = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Доза" });
s3.addText("Доза: три ряди зростають, один — ні", { placeholder: "title" });

const cats = ["EC20", "EC50", "EC90"];
s3.addChart(pres.ChartType.line, [
  { name: "Cmpd 2", labels: cats, values: [6.81, 8.51, 17.70] },
  { name: "Piperine", labels: cats, values: [2.13, 6.15, 13.01] },
  { name: "Cmpd 1", labels: cats, values: [1.30, 5.76, 11.12] },
  { name: "Cmpd 3", labels: cats, values: [2.01, 12.34, 7.51] },
  { name: "поріг шуму 3,4", labels: cats, values: [3.4, 3.4, 3.4] },
], {
  x: M, y: TOP, w: 7.5, h: 5.0, objectName: "doseChart",
  chartColors: [ORANGE, INK, TEAL, SLATE, "C9A89A"],
  lineSize: 3, lineDataSymbolSize: 9, lineSmooth: false,
  showTitle: true, title: "Сила ефекту (RMS z) проти концентрації",
  titleFontFace: "+mn-lt", titleFontSize: 14, titleColor: INK,
  showLegend: true, legendPos: "b", legendFontFace: "+mn-lt", legendFontSize: 12, legendColor: BODY,
  catAxisLabelFontFace: "+mn-lt", catAxisLabelFontSize: 12, catAxisLabelColor: BODY,
  valAxisLabelFontFace: "+mn-lt", valAxisLabelFontSize: 12, valAxisLabelColor: BODY,
  valAxisMinVal: 0, valAxisMaxVal: 20, valAxisMajorUnit: 5,
  valGridLine: { color: "E6E9E3", size: 1 }, catGridLine: { style: "none" },
  valAxisLineColor: LINE, catAxisLineColor: INK,
  valAxisTitle: "RMS z", showValAxisTitle: true,
  valAxisTitleFontFace: "+mn-lt", valAxisTitleFontSize: 12, valAxisTitleColor: BODY,
});

block(s3, { x: RX, y: TOP, w: RW, head: "Монотонність",
  text: "Piperine, Cmpd 1 і Cmpd 2 зростають із дозою. Cmpd 3 — ні: на EC50 ефект 12,3, на EC90 лише 7,5." });
block(s3, { x: RX, y: TOP + 1.5, w: RW, head: "Чому Cmpd 3 ламається", color: ORANGE, h: 2.1,
  text: "На EC90 лишається 32 % клітин. Одна лунка з чотирьох (L5) дає RMS 13,0 проти 7,5 по умові, " +
        "і саме ця умова найсильніше змінюється при вилученні однієї лунки. За масової загибелі профіль " +
        "описує вже відібрану популяцію тих, хто вижив, а не саму дію сполуки." });
block(s3, { x: RX, y: TOP + 3.75, w: RW, head: "Межа знизу, а не відсутність ефекту", color: SLATE,
  text: "Три EC20 з чотирьох лежать нижче порога. На сліпому кейсі з підсадженим ефектом відомого " +
        "розміру метод не побачив зсувів рівно такої величини. Отже це межа чутливості при чотирьох лунках." });
s3.addNotes(
  "Три сполуки монотонні. Cmpd 3 — ні, і ми це не згладжували.\n\n" +
  "На EC90 у Cmpd 3 лишилося 32 % клітин. Коли гине дві третини популяції, профіль описує " +
  "вже не дію сполуки, а те, хто вижив. Плюс лунка L5 різко вибивається.\n\n" +
  "Чесно: ряд із трьох точок виходить зростаючим випадково у 16–18 % прогонів нульової моделі, " +
  "тож одна немонотонність сама по собі — слабкий доказ. Ми спираємося на загибель клітин.\n\n" +
  "Про EC20 формулювання точне: не «ефекту немає», а «ефект такого розміру цим дизайном не виявляється».");

// ======================================================= 5. structures
pres.addSection({ title: "Структури й розрізнення" });
const s4 = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Структури й розрізнення" });
s4.addText("Структури спільні, акценти різні", { placeholder: "title" });

// --- heat map geometry: 13 conditions x 9 object-channel groups
const LBLW = 2.1, CW = 1.12, CH = 0.27, GX = M + LBLW, GY = 1.68;

// channel band: label, fill, text colour, how many columns it spans
const bands = [
  ["ДНК", "DCE6F2", "2A5486", 1],
  ["ЕР", "D6E8E1", "185A4A", 2],
  ["РНК і ядерця", "E6DEEE", "5F3E7A", 2],
  ["Актин і мембрана", "F2E0D4", "A85326", 2],
  ["Мітохондрії", "F0DBD9", "8C2A24", 2],
];
let bx = GX;
bands.forEach(([lbl, fill, col, span], i) => {
  const w = span * CW;
  s4.addText(lbl, { x: bx, y: 1.14, w, h: 0.28, fontSize: 11, bold: true, color: col,
    fill: { color: fill }, align: "center", valign: "middle", isTextBox: true, margin: 0,
    objectName: "band" + (i + 1) });
  bx += w;
});
s4.addText("канал зйомки", { x: M, y: 1.14, w: LBLW - 0.1, h: 0.28, fontSize: 11, italic: true,
  color: MUTED, align: "right", valign: "middle", isTextBox: true, margin: 0 });

const objs = ["Ядро 23", "Ядро 9", "Клітина 11", "Ядро 8", "Клітина 21",
              "Клітина 13", "Органели 11", "Ядро 6", "Клітина 6"];
objs.forEach((o, j) => {
  s4.addText(o, { x: GX + j * CW, y: 1.42, w: CW, h: 0.26, fontSize: 10, color: MUTED,
    align: "center", valign: "middle", isTextBox: true, margin: 0 });
});
s4.addText("що обвели · ознак", { x: M, y: 1.42, w: LBLW - 0.1, h: 0.26, fontSize: 10, italic: true,
  color: MUTED, align: "right", valign: "middle", isTextBox: true, margin: 0 });

const grid = [
  ["DMSO (контроль)", [0.2, 0.2, 0.2, 0.3, 0.2, 0.1, 0.1, 0.1, 0.2]],
  ["Piperine EC20", [1.7, 1.4, 1.2, 1.2, 1.4, 1.9, 1.2, 1.4, 1.5]],
  ["Piperine EC50", [4.2, 2.5, 3.4, 2.7, 3.7, 6.1, 2.2, 2.1, 3.7]],
  ["Piperine EC90", [7.7, 5.1, 5.4, 4.1, 6.5, 16.8, 4.4, 2.8, 5.0]],
  ["Cmpd 1 EC20", [0.8, 0.8, 1.0, 1.1, 1.0, 1.6, 1.1, 0.8, 1.2]],
  ["Cmpd 1 EC50", [3.6, 1.5, 2.5, 2.3, 3.3, 6.8, 3.9, 2.8, 2.9]],
  ["Cmpd 1 EC90", [9.9, 4.8, 6.1, 2.0, 6.6, 5.5, 2.8, 3.9, 5.8]],
  ["Cmpd 2 EC20", [4.4, 5.1, 4.8, 2.6, 4.4, 6.5, 4.0, 1.3, 4.7]],
  ["Cmpd 2 EC50", [7.7, 3.9, 5.4, 2.4, 4.8, 4.2, 3.3, 4.1, 4.7]],
  ["Cmpd 2 EC90", [15.5, 11.7, 9.5, 7.7, 9.9, 11.3, 5.3, 5.6, 8.7]],
  ["Cmpd 3 EC20", [1.6, 1.1, 1.1, 0.9, 1.1, 2.0, 1.7, 0.4, 1.1]],
  ["Cmpd 3 EC50", [8.5, 8.6, 8.7, 5.1, 7.5, 11.2, 4.7, 2.7, 9.4]],
  ["Cmpd 3 EC90", [4.7, 5.8, 5.6, 4.3, 5.3, 9.4, 2.7, 4.5, 6.4]],
];
grid.forEach(([name, vals], i) => {
  const y = GY + i * CH;
  s4.addText(name, { x: M, y, w: LBLW - 0.1, h: CH, fontSize: 12,
    color: i === 0 ? MUTED : INK, align: "right", valign: "middle", isTextBox: true, margin: 0 });
  vals.forEach((v, j) => {
    const [fill, txt] = heatCell(v);
    s4.addText(v.toFixed(1).replace(".", ","), {
      x: GX + j * CW, y, w: CW, h: CH, fontSize: 12, color: txt, bold: v >= 10,
      fill: { color: fill }, line: { color: "FFFFFF", width: 1 },
      align: "center", valign: "middle", isTextBox: true, margin: 0,
      objectName: "cell" + i + "_" + j });
  });
});

// scale legend
s4.addText("Шкала — середнє |z| у групі", { x: M, y: 5.34, w: 2.55, h: 0.26, fontSize: 11,
  italic: true, color: MUTED, align: "right", valign: "middle", isTextBox: true, margin: 0 });
[["до 1", 0.5], ["1–2,5", 1.5], ["2,5–5", 3], ["5–7,5", 6], ["7,5–10", 8], ["10–13", 11], ["понад 13", 15]]
  .forEach(([lbl, v], i) => {
    const [fill, txt] = heatCell(v);
    s4.addText(lbl, { x: 3.25 + i * 1.15, y: 5.34, w: 1.15, h: 0.26, fontSize: 11, color: txt,
      fill: { color: fill }, line: { color: "FFFFFF", width: 1 },
      align: "center", valign: "middle", isTextBox: true, margin: 0, objectName: "leg" + i });
  });
caption(s4, M, 5.66, 12.2,
  "Число в клітинці — середнє |z| по ознаках групи; у підписі колонки — скільки в ній ознак. " +
  "Канали: wv1 DNA, wv2 ER, wv3 RNA, wv4 AGP, wv5 Mito.");

block(s4, { x: M, y: 5.94, w: 3.9, head: "Де найгарячіше", color: ORANGE, h: 0.5, fs: 13,
  text: "16,8 — мембрана й актин у Piperine на EC90. У Cmpd 2 на тій самій дозі горить ДНК ядра, 15,5." });
block(s4, { x: 4.70, y: 5.94, w: 3.9, head: "Мішені немає", h: 0.5, fs: 13,
  text: "У кожної сполуки темніє вся смуга, а не одна колонка. Видно й злам Cmpd 3." });
block(s4, { x: 8.85, y: 5.94, w: 3.9, head: "Чи розрізняються сполуки", color: SLATE, h: 0.5, fs: 13,
  text: "54 пари з 66 розділяються. На однаковій дозі: EC90 6 з 6, EC50 5 з 6, EC20 лише 1 з 6." });

s4.addNotes(
  "Карта: 13 умов у рядках, 9 біологічних груп у стовпцях. Група — це «що обвели» (ядро, клітина, " +
  "органели) плюс «у якому каналі знято». Не всі поєднання існують: органели є лише у wv4.\n\n" +
  "Склад груп ми порахували з назв ознак і звірили з офіційним описом — збігається точно.\n\n" +
  "Висновок 1: специфічної мішені немає в жодної сполуки — у кожному рядку темніє вся смуга. " +
  "Для цитотоксичних концентрацій це очікувано.\n\n" +
  "Висновок 2: акценти різні. Piperine — мембрана й актин (16,8). Cmpd 2 — ДНК ядра (15,5). " +
  "Це різні фенотипи, а не різна сила одного й того самого.\n\n" +
  "Чого карта не показує, якщо спитають: кореляцію між ознаками (сусідні часто міряють те саме), " +
  "невизначеність окремої клітинки й те, що вся шкала z завищена приблизно вдвічі через 4 лунки. " +
  "PCA як головну картинку не беремо: PC1 забирає 57 % дисперсії і фактично є «загальною силою ефекту», " +
  "а UMAP на 13 точках малює структуру, якої немає.");

// ======================================================= 6. bonus: phenotype
pres.addSection({ title: "Бонус: сполука X" });
const s5 = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Бонус: сполука X" });
s5.addText("Бонус · сполука X: фенотип у z і у відсотках", { placeholder: "title" });

const phen = [
  ["Площа клітини", "+1,0", "+3,5", "+11,5", "785,8", "114 %", TEAL],
  ["Площа ядра", "+0,3", "+3,5", "+9,3", "170,3", "109 %", TEAL],
  ["Яскравість ядра", "−0,2", "+0,1", "−3,6", "4 480,6", "92 %", ORANGE],
  ["Органел на клітину", "−1,1", "+0,9", "+5,9", "4,0", "125 %", TEAL],
  ["Кількість клітин", "−0,5", "+0,4", "−2,3", "2 175", "86 %", ORANGE],
];
s5.addTable(
  [headRow(["Ознака", "z EC20", "z EC50", "z EC80", "EC80 абс.", "% DMSO"])].concat(
    phen.map((r) => row(r.slice(0, 6), [INK, INK, INK, r[6], INK, r[6]]))),
  { x: M, y: TOP, w: 7.5, colW: [2.3, 0.85, 0.85, 0.85, 1.3, 1.35], rowH: 0.42,
    valign: "middle", margin: [2, 6, 2, 6], objectName: "phenotypeTable" });

s5.addShape(pres.ShapeType.roundRect, { x: M, y: 4.05, w: 7.5, h: 1.55, rectRadius: 0.06,
  fill: { color: SOFT }, line: { color: LINE, width: 1 }, objectName: "caveatCard" });
s5.addText([
  { text: "Читайте дві останні колонки разом із першими трьома. ", options: { bold: true, color: INK } },
  { text: "«+11,5 SD» для площі клітини означає +14 %. Великі z тут — від того, що контрольних лунок " +
          "одинадцять і вони дуже узгоджені, а не від того, що клітини невпізнанні. Мітка EC80 прийшла " +
          "з окремого тесту життєздатності: у цьому зніманні клітин менше лише на 14 %, а на EC50 їх " +
          "навіть більше за контроль (102 %).",
    options: { color: BODY } },
], { x: M + 0.22, y: 4.22, w: 7.05, h: 1.2, fontSize: 13, isTextBox: true, margin: 0,
     valign: "top", lineSpacingMultiple: 1.12 });

caption(s5, M, 5.78, 7.5,
  "Напрямок зсуву з дозою: косинус EC80 проти EC50 = +0,78, EC80 проти EC20 = +0,17, EC50 проти EC20 = +0,28.");
caption(s5, M, 6.12, 7.5,
  "MDA-MB-231 (людський потрійно-негативний рак молочної залози), 3 лунки на дозу, 11 контрольних, 19 ознак.");

block(s5, { x: RX, y: TOP, w: RW, head: "Клітини ростуть, але не діляться", h: 1.7,
  text: "Морфологія змінилася, а клітини майже не загинули. Клітина й ядро більшають, хроматин " +
        "розтікається по більшій площі — тому яскравість ядра падає, — а дискретних органел на клітину стає більше." });
block(s5, { x: RX, y: TOP + 1.95, w: RW, head: "Поріг для цього набору", color: ORANGE, h: 1.7,
  text: "Нульова модель на цих даних, 4000 прогонів: підлога 0,64, поріг 1,42 (p<0,05) і 1,77 (p<0,01). " +
        "RMS умов: EC20 0,93 (p = 0,40 — не проходить), EC50 1,50 (p = 0,03 — ледве), EC80 4,06 (p < 0,001)." });
block(s5, { x: RX, y: TOP + 3.9, w: RW, head: "Чому z тут більші, ніж в основному", color: SLATE,
  text: "Одинадцять контрольних лунок замість чотирьох: SD оцінена точніше, тож поправка на ступені " +
        "свободи мала (×1,1 проти ×2). Підлога шуму втричі нижча — тому тут видно EC50, а в основному EC20 — ні." });
s5.addNotes(
  "Бонус — інший експеримент, інша клітинна лінія, 19 ознак без текстурних. З основним завданням " +
  "напряму не порівнюється.\n\n" +
  "Спершу застереження, без якого таблицю прочитають неправильно: z великі, відсотки скромні. " +
  "Клітин на EC80 менше лише на 14 %, на EC50 їх більше за контроль. Мітка EC80 — з тесту " +
  "життєздатності, не з цього знімання.\n\n" +
  "Косинуси показують, що EC50 і EC80 — це один напрямок (+0,78), а EC20 — ще не той самий " +
  "фенотип (+0,17), що узгоджується з тим, що EC20 не проходить поріг.\n\n" +
  "Одинадцять контрольних лунок — причина, чому тут видно слабші ефекти. Це прямий аргумент " +
  "до висновку основного завдання: потрібні не нові ознаки, а більше контрольних лунок.");

// ======================================================= 7. bonus: mechanism
const s6 = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Бонус: сполука X" });
s6.addText("Бонус · вибір класу методом виключення", { placeholder: "title" });

const elim = [
  ["A — антимітотики", "Виключено", ORANGE,
   "Мітотичний арешт конденсував би хроматин: яскравість ядра росла б, а вона падає (92 %). І ядро не меншає, а більшає на 9 %."],
  ["B — інгібітори HDAC", "Лишається", SLATE,
   "Пояснює більше ядро з меншою щільністю хроматину. Але головна ознака класу — текстура ДНК, а текстурних ознак у цьому наборі немає взагалі. Виключити не можемо."],
  ["C — пошкодження ДНК", "Виключено", ORANGE,
   "За дозою, позначеною EC80, очікувалася б помітна загибель. Клітин лише на 14 % менше, а на EC50 їх навіть більше за контроль. Упевненість нижча, ніж для A та E."],
  ["D — Aurora / PLK", "Обрано", TEAL,
   "Зупинка цитокінезу: клітина росте, не ділячись, стає поліплоїдною. Єдиний клас, що пояснює разом більшу клітину, більше ядро, нижчу щільність хроматину й помірну втрату клітин."],
  ["E — mTOR, синтез білка", "Виключено", ORANGE,
   "Пригнічення mTOR зменшує розмір клітини. Тут вона на 14 % більша — пряме протиріччя, найчіткіше з усіх п'яти."],
];
s6.addTable(
  [headRow(["Клас механізму", "Вердикт", "Що каже профіль"], 3)].concat(
    elim.map(([cls, verdict, col, rest]) => [
      { text: cls, options: { fontSize: 14, color: INK, align: "left", border: hair, valign: "middle" } },
      { text: verdict, options: { fontSize: 14, color: col, bold: true, align: "left", border: hair, valign: "middle" } },
      { text: rest, options: { fontSize: 14, color: BODY, align: "left", border: hair, valign: "middle" } },
    ])),
  { x: M, y: TOP, w: 12.2, colW: [2.3, 1.35, 8.55], rowH: 0.42,
    valign: "middle", margin: [4, 6, 4, 6], objectName: "eliminationTable" });

block(s6, { x: M, y: 4.8, w: 5.85, head: "Що лишилося відкритим", color: SLATE, h: 1.6,
  text: "Цими дев'ятнадцятьма ознаками вибір D проти B не вирішується. Додатковий аргумент за D: " +
        "ціла клітина збільшилася сильніше за ядро (+14 % проти +9 %), а суто хроматиновий механізм цього не передбачає." });
block(s6, { x: 6.9, y: 4.8, w: 5.85, head: "Що б це вирішило", h: 1.6,
  text: "Текстурні ознаки каналу ДНК, пряма оцінка плоїдності за інтегральною інтенсивністю ядра, " +
        "а також фарбування на фосфо-H3 чи Aurora B. У критеріях сказано: обґрунтована невизначеність " +
        "цінується вище за впевнене твердження без аргументів." });
s6.addNotes(
  "Порядок на слайді — за літерами, але розповідати зручніше від найчіткішого протиріччя: " +
  "E, потім A, потім C, і наприкінці B проти D.\n\n" +
  "E: mTOR зменшує клітину, у нас більша. A: арешт конденсує хроматин, у нас яскравість падає, " +
  "а ядро росте. C: за EC80 була б загибель, її немає.\n\n" +
  "B і D обидва пояснюють «велике ядро з розрідженим хроматином». Розводить їх лише текстура " +
  "ДНК, якої в наборі немає. Тому кажемо: обрано D, але B не виключене — і це сказано на слайді, " +
  "а не замовчано.\n\n" +
  "Якщо спитають, чому не порівняли X із Piperine чи Cmpd 1-3: інша лінія, інший протокол " +
  "сегментації, інший набір ознак. Порівнювати можна напрямки окремих ознак, не вектори.");

// ======================================================= 8. bonus: checks
const s7 = pres.addSlide({ masterName: "CONTENT", sectionTitle: "Бонус: сполука X" });
s7.addText("Бонус · що перевірено, а що ні", { placeholder: "title" });

const checks = [
  ["profiles.csv = медіана normalized_wells.csv", "max |diff| = 0", TEAL],
  ["feature_summary median_z = profiles.csv", "max |diff| = 0", TEAL],
  ["Кількість лунок: DMSO 11, по 3 на дозу", "збігається", TEAL],
  ["Обсяг карти: H–L × 14–17, 68 лунок поза набором", "збігається", TEAL],
  ["Поріг шуму з нульової моделі, 4000 прогонів", "1,42 / 1,77", TEAL],
  ["Склад ознак: 19 колонок", "різних лише 18", ORANGE],
  ["Перерахунок від сирих вимірювань", "не виконано", ORANGE],
];
s7.addTable(
  [headRow(["Що перевіряли", "Результат"], 1)].concat(
    checks.map(([what, res, col]) => [
      { text: what, options: { fontSize: 14, color: INK, align: "left", border: hair, valign: "middle" } },
      { text: res, options: { fontSize: 14, color: col, bold: true, align: "right", border: hair, valign: "middle" } },
    ])),
  { x: M, y: TOP, w: 7.5, colW: [5.3, 2.2], rowH: 0.42,
    valign: "middle", margin: [2, 6, 2, 6], objectName: "checksTable" });

s7.addShape(pres.ShapeType.roundRect, { x: M, y: 4.95, w: 7.5, h: 1.5, rectRadius: 0.06,
  fill: { color: SOFT }, line: { color: LINE, width: 1 }, objectName: "defectCard" });
s7.addText([
  { text: "Знайдений дефект. ", options: { bold: true, color: ORANGE } },
  { text: "Колонки «Nuclei Nuclei Count wv1» та «Cells Cell Count wv5» збігаються побайтово в усіх " +
          "двадцяти лунках. Тобто кількість клітин входить у RMS двічі, а перевірка в коді звіряє лише " +
          "кількість колонок (19), тож проходить. На вибір класу це не впливає — обидві дубльовані " +
          "колонки дають слабкий z, — але перевірку варто змінити на кількість різних колонок.",
    options: { color: BODY } },
], { x: M + 0.22, y: 5.12, w: 7.05, h: 1.2, fontSize: 13, isTextBox: true, margin: 0,
     valign: "top", lineSpacingMultiple: 1.12 });

block(s7, { x: RX, y: TOP, w: RW, head: "Чого ми не зробили", color: ORANGE, h: 1.7,
  text: "Не перерахували бонус від сирих вимірювань: цього файла в репозиторії немає. " +
        "Перевірили лише внутрішню узгодженість збережених таблиць — вона повна, але це не те саме, " +
        "що незалежний перерахунок." });
block(s7, { x: RX, y: TOP + 1.95, w: RW, head: "Межа нульової моделі тут", color: SLATE, h: 1.7,
  text: "Пул залишків для перемішування — лише 20 векторів проти 52 в основному завданні. " +
        "Поріг 1,42 оцінений грубіше. Тому EC50 з p = 0,03 ми називаємо «ледве проходить», " +
        "а не «впевнений сигнал»." });
block(s7, { x: RX, y: TOP + 3.9, w: RW, head: "Чому критерій r ≥ 0,8 тут не застосовували",
  text: "Так вимагає саме бонусне завдання: при дев'ятнадцяти ознаках, де ефект зосереджений у кількох, " +
        "кореляція профілів занижена. Аналіз вели на рівні окремих ознак, а не профілів." });
s7.addNotes(
  "Цей слайд — про довіру до бонусних чисел. Усе, що можна було звірити всередині збережених " +
  "таблиць, звірене й сходиться до нуля.\n\n" +
  "Два чесні мінуси. Перший: сирого файла бонусу в репозиторії немає, тож незалежного перерахунку " +
  "ми не робили. Другий: пул залишків для нульової моделі — 20 векторів, тож поріг 1,42 грубіший " +
  "за основний.\n\n" +
  "Дефект із дубльованими колонками знайшли під час перевірки складу ознак: 19 колонок, але " +
  "різних 18. Assert у коді перевіряє len(bonus_features) == 19 і тому мовчить.\n\n" +
  "Це остання змістовна частина — далі питання.");

// ---------------------------------------------------------------- write
// pptxgenjs leaves a directory entry in the ZIP for every folder. PowerPoint on the
// desktop does not mind, but files carrying them have failed to open or co-edit through
// cloud storage, so repack without them.
async function dropFolderEntries(file) {
  const fs = require("fs");
  const JSZip = require("jszip");
  const zip = await JSZip.loadAsync(fs.readFileSync(file));
  const clean = new JSZip();
  let dropped = 0;
  for (const name of Object.keys(zip.files)) {
    const entry = zip.files[name];
    if (entry.dir) { dropped += 1; continue; }
    // createFolders: false, or JSZip puts the directory entries straight back.
    clean.file(name, await entry.async("nodebuffer"), { createFolders: false });
  }
  fs.writeFileSync(file, await clean.generateAsync({
    type: "nodebuffer", compression: "DEFLATE", compressionOptions: { level: 9 },
  }));
  return dropped;
}

const out = path.join(__dirname, "Cell-Painting-4T1.pptx");
pres.writeFile({ fileName: out }).then(async () => {
  // Writing the theme palette into the package is optional: every colour on the
  // slides is a literal hex value, so the deck looks the same without it. It only
  // makes PowerPoint's own colour picker offer this palette.
  if (process.env.PPTX_SKILL) {
    const { applyTheme } = require(process.env.PPTX_SKILL + "/scripts/apply_theme.js");
    await applyTheme(out, THEME);
  }
  const dropped = await dropFolderEntries(out);
  console.log("written:", out, "| folder entries removed:", dropped);
});
