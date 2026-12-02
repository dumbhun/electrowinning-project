/*
  Standalone C++ digital twin + benchmark: voltage-stepped sequential electrowinning.
  Same controller logic as DES_electrowinning_twin.ino. After the run it writes
  results.html (final report). While running it also updates live.html (live graph).

  Build:  g++ -O2 -o twin electrowinning_twin.cpp
  Run:    ./twin                         (baseline, Cu -> Ni -> Co)
          ./twin --order wrong           (Cu -> Co -> Ni, shows co-deposition)
          ./twin --stop 5 --noise 5      (stop at 5 % of peak current, 5 % noise)
          ./twin --speed 200             (simulated seconds per real second; default 100, 0 = instant)
          ./twin --no-open               (do not open the browser)
          ./twin --log serial_log.txt    (also write CSV log for plot_twin.py)

  PARAMETER SOURCES
  - Ni -0.8 V, Co -1.1 V: Chang & Kuan, Sep. Purif. Technol. 377, 134284 (2025), ChCl-urea DES.
  - Ni-before-Co and purity range: UNIST ethaline (ChCl:EG) Ni/Co paper.
  - ASSUMED: Cu onset, feed masses, rate constant, background current, noise.
*/
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <chrono>
#include <thread>

static const double FARADAY = 96485.0;
enum { NM = 3, NS = 3 };
static const char  *NAME[NM]    = {"Cu", "Ni", "Co"};
static const double MW[NM]      = {63.546, 58.693, 58.933};
static const int    Z[NM]       = {2, 2, 2};
static const double FEED_MG[NM] = {20.0, 40.0, 50.0};     // ASSUMED
static const double E_ON[NM]    = {-0.20, -0.70, -1.00};  // Cu ASSUMED; Ni/Co from literature

static const double K_RATE = 1.0 / 600.0;   // ASSUMED
static const double I_BG   = 0.001;         // ASSUMED
static const double DT = 1.0, MAX_STAGE_S = 7200.0;

// run-time options
static bool   safeOrder = true, openBrowser = true;
static double stopFrac = 0.03, noise = 0.01, speed = 100.0;
static int    stageMetal[NS];
static double stageV[NS];

// simulated cell
static double N[NM], dep[NS][NM];

// controller
static int    stage = 0;
static double Q = 0, Ipeak = 0, tStage = 0, tTotal = 0, energyJ = 0;
static double estMg[NS], tS[NS];
static bool   timedOut[NS];
static unsigned stepCount = 0;

// history for plotting
static std::vector<double> hT, hI, hE;
static std::vector<int>    hS;

// benchmark rows
struct Row { int metal; double feed, trueMg, est, rec, err, pur, t; bool valid, ok, to; };
static Row rows[NS];
static int passedCount = 0;
// live view state
static double curE = 0, curI = 0, curQ = 0, curEst = 0;
static int curStage = 0;

static double cellStep(double E, double dt, int s) {
  double I = 0;
  for (int m = 0; m < NM; m++) {
    if (E <= E_ON[m] && N[m] > 0) {
      double dn = K_RATE * N[m] * dt;
      N[m] -= dn; dep[s][m] += dn;
      I += Z[m] * FARADAY * dn / dt;
    }
  }
  I += I_BG;
  I *= 1.0 + noise * ((rand() % 201 - 100) / 100.0);
  return I;
}

static void finishStage(bool to) {
  int m = stageMetal[stage];
  estMg[stage] = Q * MW[m] / (Z[m] * FARADAY) * 1000.0;   // Faraday's law
  tS[stage] = tStage; timedOut[stage] = to;
  Q = 0; Ipeak = 0; tStage = 0; stage++;
}

static void computeRows() {
  passedCount = 0;
  for (int s = 0; s < NS; s++) {
    int m = stageMetal[s];
    double trueMg = dep[s][m] * MW[m] * 1000.0, totMg = 0, allMg = 0;
    for (int k = 0; k < NM; k++) totMg += dep[s][k] * MW[k] * 1000.0;
    for (int t = 0; t < NS; t++) allMg += dep[t][m] * MW[m] * 1000.0;
    Row &r = rows[s];
    r.metal = m; r.feed = FEED_MG[m]; r.trueMg = trueMg; r.est = estMg[s];
    r.rec = 100.0 * allMg / FEED_MG[m];
    r.valid = trueMg > 0.01 && totMg > 0.01;
    r.err = r.valid ? 100.0 * (estMg[s] - trueMg) / trueMg : 0;
    r.pur = r.valid ? 100.0 * trueMg / totMg : 0;
    r.t = tS[s]; r.to = timedOut[s];
    r.ok = r.valid && !r.to && r.rec >= 95.0 && fabs(r.err) <= 5.0 && r.pur >= 96.0;
    if (r.ok) passedCount++;
  }
}

static void printReport(FILE *f) {
  fprintf(f, "\n===== BENCHMARK =====\n");
  fprintf(f, "Targets: recovery>=95%%, |mass error|<=5%%, purity>=96%%\n");
  fprintf(f, "metal,feed_mg,true_mg,est_mg,recovery%%,err%%,purity%%,t_s,PASS\n");
  for (int s = 0; s < NS; s++) {
    const Row &r = rows[s];
    fprintf(f, "%s,%.1f,%.2f,%.2f,%.1f,", NAME[r.metal], r.feed, r.trueMg, r.est, r.rec);
    if (r.valid) fprintf(f, "%.2f,%.2f,", r.err, r.pur); else fprintf(f, "n/a,n/a,");
    fprintf(f, "%.0f,%s\n", r.t, r.ok ? "PASS" : (r.to ? "FAIL(timeout)" : "FAIL"));
  }
  fprintf(f, "Total time (s): %.0f\n", tTotal);
  fprintf(f, "Charge-based energy (Wh): %.3f\n", energyJ / 3600.0);
  fprintf(f, "Stages passed: %d/%d\n", passedCount, NS);
}


// Aligned, human-readable benchmark table for the console
static void printPretty(FILE *f) {
  fprintf(f, "\n==================== BENCHMARK ====================\n");
  fprintf(f, "Targets: recovery >= 95 %%, |mass error| <= 5 %%, purity >= 96 %%\n\n");
  fprintf(f, " %-5s | %9s | %9s | %9s | %8s | %9s | %8s | %8s | %s\n",
          "Metal", "Feed (mg)", "True (mg)", "Est. (mg)", "Recovery", "Mass err", "Purity", "Time (s)", "Result");
  fprintf(f, "-------+-----------+-----------+-----------+----------+-----------+----------+----------+----------------\n");
  for (int s = 0; s < NS; s++) {
    const Row &r = rows[s];
    fprintf(f, " %-5s | %9.1f | %9.2f | %9.2f | %6.1f %% | ", NAME[r.metal], r.feed, r.trueMg, r.est, r.rec);
    if (r.valid) fprintf(f, "%+7.2f %% | %6.2f %% | ", r.err, r.pur);
    else         fprintf(f, "%9s | %8s | ", "n/a", "n/a");
    fprintf(f, "%8.0f | %s\n", r.t, r.ok ? "PASS" : (r.to ? "FAIL (timeout)" : "FAIL"));
  }
  fprintf(f, "-------+-----------+-----------+-----------+----------+-----------+----------+----------+----------------\n\n");
  int h = (int)(tTotal / 3600), mn = (int)(fmod(tTotal, 3600) / 60);
  fprintf(f, "Total process time : %.0f s (%d h %02d min simulated)\n", tTotal, h, mn);
  fprintf(f, "Charge-based energy: %.3f Wh\n", energyJ / 3600.0);
  fprintf(f, "Stages passed      : %d / %d  ->  %s\n", passedCount, NS,
          passedCount == NS ? "ALL PASS" : "SOME STAGES FAILED");
}

// ---------- HTML / SVG report ----------
static void writeHtml(const char *path) {
  FILE *f = fopen(path, "w");
  if (!f) { fprintf(stderr, "Cannot write %s\n", path); return; }

  fprintf(f, "<!DOCTYPE html><html><head><meta charset=\"utf-8\"><title>Electrowinning twin results</title>"
             "<style>body{font-family:Arial,Helvetica,sans-serif;background:#fff;color:#222;margin:24px;max-width:960px}"
             "h1{font-size:22px}h2{font-size:17px;margin-top:28px}table{border-collapse:collapse;font-size:14px}"
             "td,th{border:1px solid #bbb;padding:6px 10px;text-align:right}th{background:#eef}"
             ".pass{color:#0a7d2c;font-weight:bold}.fail{color:#c0201c;font-weight:bold}.note{color:#555;font-size:13px}</style></head><body>");
  fprintf(f, "<h1>Sequential electrowinning digital twin</h1>");
  fprintf(f, "<p class=\"note\">Order: %s | stop at %.0f%% of peak current | noise %.0f%% | simulated plant, literature-anchored parameters (not experimental data)</p>",
          safeOrder ? "Cu &rarr; Ni &rarr; Co" : "Cu &rarr; Co &rarr; Ni (wrong order)", stopFrac * 100, noise * 100);

  // ---- chart 1: current + potential ----
  const double W = 900, H = 400, ml = 70, mr = 70, mt = 30, mb = 55;
  const double pw = W - ml - mr, ph = H - mt - mb;
  double imax = 1;
  for (double v : hI) if (v > imax) imax = v;
  imax *= 1.08;
  const double EMAX = 1.2;
  auto X  = [&](double t) { return ml + t / tTotal * pw; };
  auto YI = [&](double i) { return mt + ph - i / imax * ph; };
  auto YE = [&](double e) { return mt + (-e / EMAX) * ph; };

  fprintf(f, "<h2>1. Current decay and voltage steps</h2>");
  fprintf(f, "<svg width=\"%.0f\" height=\"%.0f\" viewBox=\"0 0 %.0f %.0f\" xmlns=\"http://www.w3.org/2000/svg\" style=\"background:#fff;border:1px solid #ddd\">", W, H, W, H);
  for (int k = 0; k <= 5; k++) {
    double y = mt + ph - k * ph / 5.0;
    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#e5e5e5\"/>", ml, y, ml + pw, y);
    fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"11\" fill=\"#1f5fbf\" text-anchor=\"end\">%.0f</text>", ml - 6, y + 4, imax * k / 5.0);
    fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"11\" fill=\"#c0392b\">%.1f</text>", ml + pw + 6, mt + k * ph / 5.0 + 4, -EMAX * k / 5.0);
  }
  for (int k = 0; k <= 6; k++) {
    double t = tTotal * k / 6.0;
    fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"11\" fill=\"#444\" text-anchor=\"middle\">%.0f</text>", X(t), mt + ph + 18, t);
  }
  fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"12\" fill=\"#444\" text-anchor=\"middle\">Time (s)</text>", ml + pw / 2, H - 10);
  fprintf(f, "<text x=\"16\" y=\"%.1f\" font-size=\"12\" fill=\"#1f5fbf\" transform=\"rotate(-90 16 %.1f)\" text-anchor=\"middle\">Current (mA)</text>", mt + ph / 2, mt + ph / 2);
  fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"12\" fill=\"#c0392b\" transform=\"rotate(90 %.1f %.1f)\" text-anchor=\"middle\">Potential (V)</text>", W - 14, mt + ph / 2, W - 14, mt + ph / 2);

  // stage boundaries + labels
  int prev = -1;
  for (size_t i = 0; i < hT.size(); i++) {
    if (hS[i] != prev) {
      double x = X(hT[i]);
      fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#999\" stroke-dasharray=\"4 3\"/>", x, mt, x, mt + ph);
      fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"12\" font-weight=\"bold\" fill=\"#333\">%s</text>", x + 5, mt + 14, NAME[stageMetal[hS[i]]]);
      prev = hS[i];
    }
  }
  // potential (step)
  fprintf(f, "<polyline fill=\"none\" stroke=\"#c0392b\" stroke-width=\"1.6\" stroke-dasharray=\"6 3\" points=\"");
  for (size_t i = 0; i < hT.size(); i += 5) fprintf(f, "%.1f,%.1f ", X(hT[i]), YE(hE[i]));
  fprintf(f, "\"/>");
  // current
  fprintf(f, "<polyline fill=\"none\" stroke=\"#1f5fbf\" stroke-width=\"1.8\" points=\"");
  for (size_t i = 0; i < hT.size(); i += 5) fprintf(f, "%.1f,%.1f ", X(hT[i]), YI(hI[i]));
  fprintf(f, "\"/></svg>");

  // ---- chart 2: mass bars ----
  const double W2 = 700, H2 = 360, ml2 = 60, mt2 = 30, mb2 = 50, pw2 = W2 - ml2 - 20, ph2 = H2 - mt2 - mb2;
  double mmax = 1;
  for (int s = 0; s < NS; s++) { mmax = fmax(mmax, rows[s].feed); mmax = fmax(mmax, rows[s].est); mmax = fmax(mmax, rows[s].trueMg); }
  mmax *= 1.1;
  fprintf(f, "<h2>2. Benchmark: feed vs true deposited vs controller estimate (mg)</h2>");
  fprintf(f, "<svg width=\"%.0f\" height=\"%.0f\" viewBox=\"0 0 %.0f %.0f\" xmlns=\"http://www.w3.org/2000/svg\" style=\"background:#fff;border:1px solid #ddd\">", W2, H2, W2, H2);
  for (int k = 0; k <= 5; k++) {
    double y = mt2 + ph2 - k * ph2 / 5.0;
    fprintf(f, "<line x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\" stroke=\"#e5e5e5\"/>", ml2, y, ml2 + pw2, y);
    fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"11\" fill=\"#444\" text-anchor=\"end\">%.0f</text>", ml2 - 6, y + 4, mmax * k / 5.0);
  }
  const char *cols[3] = {"#9aa5b1", "#2e8b57", "#1f5fbf"};
  const char *labs[3] = {"Feed", "True deposited", "Controller estimate"};
  double gw = pw2 / NS;
  for (int s = 0; s < NS; s++) {
    double v[3] = {rows[s].feed, rows[s].trueMg, rows[s].est};
    double bw = gw / 4.5;
    for (int b = 0; b < 3; b++) {
      double x = ml2 + s * gw + gw * 0.15 + b * bw;
      double h = v[b] / mmax * ph2;
      fprintf(f, "<rect x=\"%.1f\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" fill=\"%s\"/>", x, mt2 + ph2 - h, bw - 3, h, cols[b]);
      fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"10\" fill=\"#333\" text-anchor=\"middle\">%.1f</text>", x + (bw - 3) / 2, mt2 + ph2 - h - 4, v[b]);
    }
    fprintf(f, "<text x=\"%.1f\" y=\"%.1f\" font-size=\"13\" font-weight=\"bold\" fill=\"#333\" text-anchor=\"middle\">%s stage</text>", ml2 + s * gw + gw / 2.2, mt2 + ph2 + 20, NAME[rows[s].metal]);
  }
  for (int b = 0; b < 3; b++) {
    fprintf(f, "<rect x=\"%.1f\" y=\"8\" width=\"11\" height=\"11\" fill=\"%s\"/><text x=\"%.1f\" y=\"18\" font-size=\"11\" fill=\"#333\">%s</text>",
            ml2 + b * 170, cols[b], ml2 + b * 170 + 15, labs[b]);
  }
  fprintf(f, "</svg>");

  // ---- table ----
  fprintf(f, "<h2>3. Benchmark table</h2><p class=\"note\">Targets: recovery &ge; 95%%, |mass error| &le; 5%%, purity &ge; 96%%</p>");
  fprintf(f, "<table><tr><th>Metal</th><th>Feed (mg)</th><th>True (mg)</th><th>Estimate (mg)</th><th>Recovery %%</th><th>Mass error %%</th><th>Purity %%</th><th>Time (s)</th><th>Result</th></tr>");
  for (int s = 0; s < NS; s++) {
    const Row &r = rows[s];
    fprintf(f, "<tr><td>%s</td><td>%.1f</td><td>%.2f</td><td>%.2f</td><td>%.1f</td>", NAME[r.metal], r.feed, r.trueMg, r.est, r.rec);
    if (r.valid) fprintf(f, "<td>%.2f</td><td>%.2f</td>", r.err, r.pur); else fprintf(f, "<td>n/a</td><td>n/a</td>");
    fprintf(f, "<td>%.0f</td><td class=\"%s\">%s</td></tr>", r.t, r.ok ? "pass" : "fail", r.ok ? "PASS" : (r.to ? "FAIL (timeout)" : "FAIL"));
  }
  fprintf(f, "</table><p>Total time: %.0f s &nbsp;|&nbsp; Charge-based energy: %.3f Wh &nbsp;|&nbsp; Stages passed: <b>%d/%d</b></p>", tTotal, energyJ / 3600.0, passedCount, NS);
  fprintf(f, "<p class=\"note\">Parameters marked ASSUMED in the source (Cu onset, feed masses, rate constant, background current) are illustrative. "
             "This verifies the controller logic on a simulated plant; it is not experimental validation.</p></body></html>");
  fclose(f);
}


// ---------- live view (live.html polls live_data.js) ----------
static void writeLive(bool done) {
  FILE *f = fopen("live_data.tmp", "w");
  if (!f) return;
  fprintf(f, "window.LIVE={done:%s,speed:%.0f,order:\"%s\",stop:%.0f,noise:%.0f,names:[",
          done ? "true" : "false", speed, safeOrder ? "Cu->Ni->Co" : "Cu->Co->Ni (wrong)", stopFrac * 100, noise * 100);
  for (int s = 0; s < NS; s++) fprintf(f, "%s\"%s\"", s ? "," : "", NAME[stageMetal[s]]);
  fprintf(f, "],t:[");
  size_t n = hT.size();
  for (size_t i = 0; i < n; i += 5) fprintf(f, "%s%.0f", i ? "," : "", hT[i]);
  fprintf(f, "],i:[");
  for (size_t i = 0; i < n; i += 5) fprintf(f, "%s%.2f", i ? "," : "", hI[i]);
  fprintf(f, "],e:[");
  for (size_t i = 0; i < n; i += 5) fprintf(f, "%s%.2f", i ? "," : "", hE[i]);
  fprintf(f, "],s:[");
  for (size_t i = 0; i < n; i += 5) fprintf(f, "%s%d", i ? "," : "", hS[i]);
  int sc = curStage < NS ? curStage : NS - 1;
  fprintf(f, "],cur:{t:%.0f,stage:%d,metal:\"%s\",E:%.2f,I:%.2f,Q:%.2f,est:%.2f,feed:%.1f},",
          tTotal, curStage, NAME[stageMetal[sc]], curE, curI, curQ, curEst, FEED_MG[stageMetal[sc]]);
  fprintf(f, "rows:[");
  if (done) {
    for (int s = 0; s < NS; s++) {
      const Row &r = rows[s];
      fprintf(f, "%s{m:\"%s\",feed:%.1f,tr:%.2f,est:%.2f,rec:%.1f,err:%.2f,pur:%.2f,t:%.0f,valid:%s,ok:%s,to:%s}",
              s ? "," : "", NAME[r.metal], r.feed, r.trueMg, r.est, r.rec, r.err, r.pur, r.t,
              r.valid ? "true" : "false", r.ok ? "true" : "false", r.to ? "true" : "false");
    }
  }
  fprintf(f, "],total:%.0f,energy:%.3f,passed:%d};\n", tTotal, energyJ / 3600.0, passedCount);
  fclose(f);
  remove("live_data.js");
  rename("live_data.tmp", "live_data.js");
}

static const char *LIVE_HTML_A = R"HTML(<!DOCTYPE html><html><head><meta charset="utf-8"><title>Electrowinning twin - LIVE</title>
<style>
body{font-family:Arial,Helvetica,sans-serif;background:#fff;color:#222;margin:20px;max-width:980px}
h1{font-size:21px;margin:0 0 4px}.sub{color:#555;font-size:13px;margin-bottom:10px}
.grid{display:flex;flex-wrap:wrap;gap:10px;margin:10px 0}
.card{border:1px solid #ccd;border-radius:6px;padding:8px 14px;min-width:110px;background:#f7f8fc}
.card b{display:block;font-size:20px}.card span{font-size:12px;color:#556}
.bar{height:16px;background:#e6e8ee;border-radius:8px;overflow:hidden;width:460px;display:inline-block;vertical-align:middle}
.bar div{height:100%;background:#2e8b57;width:0}
table{border-collapse:collapse;font-size:14px;margin-top:8px}td,th{border:1px solid #bbb;padding:6px 10px;text-align:right}th{background:#eef}
.pass{color:#0a7d2c;font-weight:bold}.fail{color:#c0201c;font-weight:bold}
#status{font-weight:bold;padding:2px 10px;border-radius:10px;font-size:13px}
.run{background:#fff3cd;color:#8a6d00}.fin{background:#d4edda;color:#0a7d2c}
</style></head><body>
<h1>Electrowinning digital twin <span id="status" class="run">WAITING</span></h1>
<div class="sub" id="sub">Waiting for the simulation to start...</div>
<div class="grid">
<div class="card"><span>Time</span><b id="c_t">-</b></div>
<div class="card"><span>Stage</span><b id="c_stage">-</b></div>
<div class="card"><span>Potential</span><b id="c_E">-</b></div>
<div class="card"><span>Current</span><b id="c_I">-</b></div>
<div class="card"><span>Charge</span><b id="c_Q">-</b></div>
<div class="card"><span>Est. mass deposited</span><b id="c_est">-</b></div>
</div>
<div>Stage progress (estimate / feed): <div class="bar"><div id="bar"></div></div> <span id="bartxt"></span></div>
<div id="chart" style="margin-top:12px"></div>
<div id="tbl"></div>
<p style="color:#555;font-size:13px">Simulated plant with literature-anchored parameters (Cu onset, feed, rate constant, background current are ASSUMED). Controller verification, not experimental validation.</p>
)HTML";

static const char *LIVE_HTML_B = R"HTML(<script>
var L=null;
function chart(){
 var n=L.t.length; if(n<2) return '<p>waiting for data...</p>';
 var W=900,H=400,ml=70,mr=70,mt=30,mb=55,pw=W-ml-mr,ph=H-mt-mb,EM=1.2,k,i;
 var tmax=L.t[n-1]; if(!L.done){tmax=Math.max(tmax,600);tmax=Math.ceil(tmax/600)*600;}
 var imax=1; for(k=0;k<n;k++) if(L.i[k]>imax) imax=L.i[k]; imax*=1.08;
 function X(t){return ml+t/tmax*pw;} function YI(v){return mt+ph-v/imax*ph;} function YE(v){return mt+(-v/EM)*ph;}
 var s='<svg width="'+W+'" height="'+H+'" viewBox="0 0 '+W+' '+H+'" xmlns="http://www.w3.org/2000/svg" style="background:#fff;border:1px solid #ddd">';
 for(k=0;k<=5;k++){var y=mt+ph-k*ph/5;
  s+='<line x1="'+ml+'" y1="'+y+'" x2="'+(ml+pw)+'" y2="'+y+'" stroke="#e5e5e5"/>';
  s+='<text x="'+(ml-6)+'" y="'+(y+4)+'" font-size="11" fill="#1f5fbf" text-anchor="end">'+Math.round(imax*k/5)+'</text>';
  s+='<text x="'+(ml+pw+6)+'" y="'+(mt+k*ph/5+4)+'" font-size="11" fill="#c0392b">'+(-EM*k/5).toFixed(1)+'</text>';}
 for(k=0;k<=6;k++){var t=tmax*k/6;
  s+='<text x="'+X(t)+'" y="'+(mt+ph+18)+'" font-size="11" fill="#444" text-anchor="middle">'+Math.round(t)+'</text>';}
 s+='<text x="'+(ml+pw/2)+'" y="'+(H-10)+'" font-size="12" fill="#444" text-anchor="middle">Time (s)</text>';
 s+='<text x="16" y="'+(mt+ph/2)+'" font-size="12" fill="#1f5fbf" transform="rotate(-90 16 '+(mt+ph/2)+')" text-anchor="middle">Current (mA)</text>';
 s+='<text x="'+(W-14)+'" y="'+(mt+ph/2)+'" font-size="12" fill="#c0392b" transform="rotate(90 '+(W-14)+' '+(mt+ph/2)+')" text-anchor="middle">Potential (V)</text>';
 var prev=-1; for(i=0;i<n;i++){ if(L.s[i]!==prev){ var x=X(L.t[i]);
  s+='<line x1="'+x+'" y1="'+mt+'" x2="'+x+'" y2="'+(mt+ph)+'" stroke="#999" stroke-dasharray="4 3"/>';
  s+='<text x="'+(x+5)+'" y="'+(mt+14)+'" font-size="12" font-weight="bold" fill="#333">'+L.names[L.s[i]]+'</text>'; prev=L.s[i]; } }
 var pe='',pi=''; for(i=0;i<n;i++){pe+=X(L.t[i]).toFixed(1)+','+YE(L.e[i]).toFixed(1)+' ';pi+=X(L.t[i]).toFixed(1)+','+YI(L.i[i]).toFixed(1)+' ';}
 s+='<polyline fill="none" stroke="#c0392b" stroke-width="1.6" stroke-dasharray="6 3" points="'+pe+'"/>';
 s+='<polyline fill="none" stroke="#1f5fbf" stroke-width="1.8" points="'+pi+'"/>';
 if(!L.done) s+='<circle cx="'+X(L.t[n-1])+'" cy="'+YI(L.i[n-1])+'" r="4.5" fill="#1f5fbf"/>';
 return s+'</svg>';
}
function render(){
 var c=L.cur, st=document.getElementById('status');
 document.getElementById('sub').textContent='Order: '+L.order+' | stop at '+L.stop+'% of peak current | noise '+L.noise+'% | speed x'+L.speed+' (simulated s per real s)';
 document.getElementById('c_t').textContent=Math.round(c.t)+' s';
 document.getElementById('c_stage').textContent=(L.done?'done':c.metal);
 document.getElementById('c_E').textContent=c.E.toFixed(2)+' V';
 document.getElementById('c_I').textContent=c.I.toFixed(1)+' mA';
 document.getElementById('c_Q').textContent=c.Q.toFixed(1)+' C';
 document.getElementById('c_est').textContent=c.est.toFixed(2)+' mg '+c.metal;
 var pct=Math.max(0,Math.min(100,c.est/c.feed*100));
 document.getElementById('bar').style.width=pct+'%';
 document.getElementById('bartxt').textContent=c.metal+': '+c.est.toFixed(1)+' / '+c.feed.toFixed(1)+' mg ('+pct.toFixed(0)+'%)';
 st.textContent=L.done?'COMPLETE':'RUNNING'; st.className=L.done?'fin':'run';
 document.getElementById('chart').innerHTML=chart();
 if(L.done&&L.rows.length){
  var h='<h3>Benchmark (targets: recovery &ge; 95%, |mass error| &le; 5%, purity &ge; 96%)</h3><table><tr><th>Metal</th><th>Feed (mg)</th><th>True (mg)</th><th>Estimate (mg)</th><th>Recovery %</th><th>Mass error %</th><th>Purity %</th><th>Time (s)</th><th>Result</th></tr>';
  for(var i=0;i<L.rows.length;i++){var r=L.rows[i];
   h+='<tr><td>'+r.m+'</td><td>'+r.feed.toFixed(1)+'</td><td>'+r.tr.toFixed(2)+'</td><td>'+r.est.toFixed(2)+'</td><td>'+r.rec.toFixed(1)+'</td>'+(r.valid?'<td>'+r.err.toFixed(2)+'</td><td>'+r.pur.toFixed(2)+'</td>':'<td>n/a</td><td>n/a</td>')+'<td>'+r.t+'</td><td class="'+(r.ok?'pass':'fail')+'">'+(r.ok?'PASS':(r.to?'FAIL (timeout)':'FAIL'))+'</td></tr>';}
  h+='</table><p>Total time: '+L.total+' s | Charge-based energy: '+L.energy+' Wh | Stages passed: <b>'+L.passed+'/'+L.rows.length+'</b></p>';
  document.getElementById('tbl').innerHTML=h;
 }
}
function poll(){
 var s=document.createElement('script'); s.src='live_data.js?'+Date.now();
 s.onload=function(){L=window.LIVE; s.remove(); if(L){render(); if(L.done) return;} setTimeout(poll,400);};
 s.onerror=function(){s.remove(); setTimeout(poll,400);};
 document.head.appendChild(s);
}
poll();
</script></body></html>
)HTML";

static void writeLivePage() {
  FILE *f = fopen("live.html", "w");
  if (!f) return;
  fputs(LIVE_HTML_A, f);
  fputs(LIVE_HTML_B, f);
  fclose(f);
}

static void openFile(const char *path) {
#ifdef _WIN32
  char cmd[256]; snprintf(cmd, sizeof cmd, "start \"\" \"%s\"", path);
#elif __APPLE__
  char cmd[256]; snprintf(cmd, sizeof cmd, "open \"%s\"", path);
#else
  char cmd[256]; snprintf(cmd, sizeof cmd, "xdg-open \"%s\" >/dev/null 2>&1 &", path);
#endif
  if (system(cmd) != 0) printf("Could not auto-open the browser; open %s manually.\n", path);
}

int main(int argc, char **argv) {
  const char *logPath = nullptr;
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "--order") && i + 1 < argc) safeOrder = strcmp(argv[++i], "wrong") != 0;
    else if (!strcmp(argv[i], "--stop") && i + 1 < argc) stopFrac = atof(argv[++i]) / 100.0;
    else if (!strcmp(argv[i], "--noise") && i + 1 < argc) noise = atof(argv[++i]) / 100.0;
    else if (!strcmp(argv[i], "--log") && i + 1 < argc) logPath = argv[++i];
    else if (!strcmp(argv[i], "--speed") && i + 1 < argc) speed = atof(argv[++i]);
    else if (!strcmp(argv[i], "--no-open")) openBrowser = false;
    else { fprintf(stderr, "Usage: %s [--order safe|wrong] [--stop PCT] [--noise PCT] [--log FILE] [--speed X] [--no-open]\n", argv[0]); return 1; }
  }
  if (safeOrder) { int m[NS] = {0,1,2}; double v[NS] = {-0.3,-0.8,-1.1}; memcpy(stageMetal,m,sizeof m); memcpy(stageV,v,sizeof v); }
  else           { int m[NS] = {0,2,1}; double v[NS] = {-0.3,-1.1,-0.8}; memcpy(stageMetal,m,sizeof m); memcpy(stageV,v,sizeof v); }

  srand(42);                                            // fixed seed = reproducible
  for (int m = 0; m < NM; m++) N[m] = FEED_MG[m] / 1000.0 / MW[m];
  FILE *log = logPath ? fopen(logPath, "w") : nullptr;
  if (log) fprintf(log, "t_s,stage,metal,E_V,I_mA,Q_C\n");

  printf("Order: %s | stop at %.0f%% of peak | noise %.0f%% | speed x%.0f\n\n",
         safeOrder ? "Cu->Ni->Co" : "Cu->Co->Ni (wrong)", stopFrac * 100, noise * 100, speed);

  const bool live = speed > 0;
  const int printEvery = live ? 20 : 600;
  using clk = std::chrono::steady_clock;
  auto wallStart = clk::now();
  auto lastWrite = wallStart;
  if (live) {
    writeLive(false);
    writeLivePage();
    printf("Live graph: live.html (updates while this runs)\n\n");
    if (openBrowser) { openFile("live.html"); std::this_thread::sleep_for(std::chrono::milliseconds(1500)); wallStart = clk::now(); lastWrite = wallStart; }
  }

  while (stage < NS) {
    int m = stageMetal[stage]; double E = stageV[stage];
    double I = cellStep(E, DT, stage);
    Q += I * DT; if (I > Ipeak) Ipeak = I;
    tStage += DT; tTotal += DT; energyJ += fabs(E) * I * DT;
    curE = E; curI = I * 1000.0; curQ = Q; curStage = stage;
    curEst = Q * MW[m] / (Z[m] * FARADAY) * 1000.0;

    hT.push_back(tTotal); hI.push_back(I * 1000.0); hE.push_back(E); hS.push_back(stage);

    if (stepCount++ % 30 == 0 && log)
      fprintf(log, "%.0f,%d,%s,%.2f,%.2f,%.2f\n", tTotal, stage, NAME[m], E, I * 1000.0, Q);
    if (((int)tTotal) % printEvery == 0) {
      printf("t=%5.0f s | %s | E=%5.2f V | I=%7.2f mA | Q=%7.2f C | %s deposited ~%5.2f / %.1f mg (%3.0f%%)\n",
             tTotal, NAME[m], E, I * 1000.0, Q, NAME[m], curEst, FEED_MG[m], 100.0 * curEst / FEED_MG[m]);
      fflush(stdout);
    }

    bool decayed = tStage > 10 && I < stopFrac * Ipeak;
    bool timeout = tStage >= MAX_STAGE_S;
    if (decayed || timeout) {
      printf(">> %s stage done at t=%.0f s%s -> stepping voltage\n", NAME[m], tTotal, (timeout && !decayed) ? " (TIMEOUT)" : "");
      fflush(stdout);
      finishStage(timeout && !decayed);
    }

    if (live) {
      auto now = clk::now();
      if (now - lastWrite > std::chrono::milliseconds(300)) { writeLive(false); lastWrite = now; }
      auto target = wallStart + std::chrono::microseconds((long long)(1e6 * tTotal / speed));
      if (target > now + std::chrono::milliseconds(1)) std::this_thread::sleep_until(target);
    }
  }
  computeRows();
  printPretty(stdout);
  if (log) { printReport(log); fclose(log); printf("\nLog written to %s\n", logPath); }

  writeHtml("results.html");
  printf("\nFinal report written to results.html\n");
  if (live) { writeLive(true); printf("Live page updated with final results (live.html)\n"); }
  else if (openBrowser) openFile("results.html");
  return 0;
}
