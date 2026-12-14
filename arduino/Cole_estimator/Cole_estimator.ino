// ============================================================
// Cole_estimator.ino
// A Lightweight Method for Parameter Estimation of the Cole-Impedance Model
// nRF52840 (Seeed XIAO BLE Sense), Arduino framework
//
// Proposed estimator (identical to cole_estimate_lightweight.m) and
// reference CNLS (cole_cnls.h, same algorithm as cole_fit_cnls.m),
// both in single precision, on the Table I datasets (data_Zx.h).
// The CNLS is started from the same 100 random initial values as in
// GNU Octave (cnls_starts_Zx.h); every start is timed, and the
// converged fit with the lowest cost is retained.
// Only the estimator calls are timed; printing and the OLED are
// outside the timed sections.
//
// Settings used for the manuscript:
//   Execution times (Table III, Sec. III-C):
//     RUN_ALL_DATASETS 1, RUN_PROPOSED 1, RUN_CNLS 1, USE_OLED 1,
//     ALPHA_STEPS {0.01f, 0.001f, 0.0001f}
//     -> copy the Serial Monitor output to data/MCU_log.txt
//   Memory usage (Verify only) and photograph for Fig. 4:
//     build A: RUN_ALL_DATASETS 0, DATASET 3, ALPHA_STEPS {0.01f},
//              USE_OLED 1, RUN_PROPOSED 1, RUN_CNLS 0
//     build B: as A, but RUN_PROPOSED 0, RUN_CNLS 1
//     -> Arduino IDE memory lines to data/MCU_memory.txt
//
// Headers data_Zx.h and cnls_starts_Zx.h: export_mcu_headers.m
// ============================================================

#include <Arduino.h>
#include <math.h>

// ============================================================
// USER SETTINGS
// ============================================================

#define RUN_ALL_DATASETS  1     // 1 -> Z1, Z2, Z3;  0 -> only DATASET
#define DATASET           3
#define USE_OLED          1     // SSD1306 128x64 (U8g2)
#define RUN_PROPOSED      1
#define RUN_CNLS          1
static const float ALPHA_STEPS[] = {0.01f, 0.001f, 0.0001f};
#define BOARD_DESCRIPTION "Seeed XIAO BLE Sense (nRF52840), Seeed mbed core 2.9.2, Arduino IDE 1.8.19"

#define CNLS_WEIGHTING    2     // no weighting, as in Freeborn 2019 and GNU Octave

#define FC_WINDOW_DEC     0.3f  // half-width (decades) of the fc refinement window

// ============================================================
// OLED (library headers before the dataset headers)
// ============================================================

#if USE_OLED
  #include <U8g2lib.h>
  #include <Wire.h>
  U8G2_SSD1306_128X64_NONAME_F_HW_I2C u8g2(U8G2_R0, U8X8_PIN_NONE);
#endif


// ============================================================
// DATA
// ============================================================

#if !RUN_ALL_DATASETS && (DATASET < 1 || DATASET > 3)
  #error "DATASET must be 1, 2 or 3."
#endif
#if RUN_ALL_DATASETS || DATASET == 1
  #include "data_Z1.h"
#endif
#if RUN_ALL_DATASETS || DATASET == 2
  #include "data_Z2.h"
#endif
#if RUN_ALL_DATASETS || DATASET == 3
  #include "data_Z3.h"
#endif

#include "cole_cnls.h"

#if RUN_CNLS
  #if RUN_ALL_DATASETS || DATASET == 1
    #include "cnls_starts_Z1.h"
  #endif
  #if RUN_ALL_DATASETS || DATASET == 2
    #include "cnls_starts_Z2.h"
  #endif
  #if RUN_ALL_DATASETS || DATASET == 3
    #include "cnls_starts_Z3.h"
  #endif
  #define P0_REF(Z) Z##_P0, Z##_CNLS_NSTARTS
#else
  #define P0_REF(Z) nullptr, 0
#endif

// types are defined before the first function (Arduino IDE prototypes)
struct DatasetRef
{
  const char*  name;
  int          N;
  const float* RR;
  const float* XX;
  const float* ff;
  const float (*P0)[4];
  int          nP0;
};

static const DatasetRef DATASETS[] =
{
#if RUN_ALL_DATASETS || DATASET == 1
  {Z1_NAME, Z1_N, Z1_RR, Z1_XX, Z1_ff, P0_REF(Z1)},
#endif
#if RUN_ALL_DATASETS || DATASET == 2
  {Z2_NAME, Z2_N, Z2_RR, Z2_XX, Z2_ff, P0_REF(Z2)},
#endif
#if RUN_ALL_DATASETS || DATASET == 3
  {Z3_NAME, Z3_N, Z3_RR, Z3_XX, Z3_ff, P0_REF(Z3)},
#endif
};
static const int N_DATASETS = sizeof(DATASETS) / sizeof(DATASETS[0]);
static const int N_ALPHA    = sizeof(ALPHA_STEPS) / sizeof(ALPHA_STEPS[0]);

struct ColeEstimate
{
  float Rinf;
  float R0;
  float C;
  float alpha;
  float fc;
  float MARD_R;
  float MARD_X;
  float totalMARD;
};


// ============================================================
// PROPOSED ESTIMATOR
// ============================================================

ColeEstimate estimateCole(const float* RR, const float* XX, const float* ff,
                          int N, float alpha_step)
{
  ColeEstimate est;

  // Number of alpha candidates.
  // Valid for step sizes for which 1/alpha_step is an integer.
  const int M_alpha =
      (int)lroundf(1.0f / alpha_step);


  // ==========================================================
  // STEP 1:
  // ESTIMATE CHARACTERISTIC FREQUENCY fc
  //
  // fc corresponds to the frequency at which |X| is maximum.
  // ==========================================================

  float maxAbsXX = fabsf(XX[0]);
  int idx = 0;

  for (int i = 1; i < N; i++)
  {
    float currentAbsXX = fabsf(XX[i]);

    if (currentAbsXX > maxAbsXX)
    {
      maxAbsXX = currentAbsXX;
      idx = i;
    }
  }

  float fc = ff[idx];
    // Refinement: least-squares parabola |X| = a + b*u + c*u^2,
  // u = ln(f/f_idx), through all points within +-FC_WINDOW_DEC
  // decades (at least idx-1..idx+1); fc = f_idx * exp(-b/(2c)).
  // The discrete value is kept if the maximum is at an edge, the
  // parabola is not concave, or the vertex lies outside the points.
  if (idx > 0 && idx < N - 1)
  {
    const float uWin = FC_WINDOW_DEC * 2.302585093f;  // decades -> ln

    float S0 = 0.0f, S1 = 0.0f, S2 = 0.0f, S3 = 0.0f, S4 = 0.0f;
    float T0 = 0.0f, T1 = 0.0f, T2 = 0.0f;
    float uMin = 0.0f, uMax = 0.0f;

    for (int k = 0; k < N; k++)
    {
      float u = logf(ff[k] / ff[idx]);

      if (fabsf(u) <= uWin || (k >= idx - 1 && k <= idx + 1))
      {
        float y  = fabsf(XX[k]);
        float u2 = u * u;
        S0 += 1.0f;  S1 += u;      S2 += u2;  S3 += u2 * u;  S4 += u2 * u2;
        T0 += y;     T1 += y * u;  T2 += y * u2;
        if (u < uMin) uMin = u;
        if (u > uMax) uMax = u;
      }
    }

    // Cramer's rule; the common determinant cancels in -b/(2c)
    float Db = S0 * (T1 * S4 - S3 * T2) - T0 * (S1 * S4 - S2 * S3) + S2 * (S1 * T2 - T1 * S2);
    float Dc = S0 * (S2 * T2 - T1 * S3) - S1 * (S1 * T2 - T1 * S2) + T0 * (S1 * S3 - S2 * S2);

    if (Dc < 0.0f)  // concave parabola
    {
      float uStar = -Db / (2.0f * Dc);
      if (uStar >= uMin && uStar <= uMax)
      {
        fc = ff[idx] * expf(uStar);
      }
    }
  }


  // ==========================================================
  // STEP 2:
  // FULL SWEEP OF alpha
  // ==========================================================

  float minError = 1.0e30f;

  float Rinf_est = 0.0f;
  float R0_est = 0.0f;
  float alpha_est = 0.0f;

  float MARD_R_est = 0.0f;
  float MARD_X_est = 0.0f;


  // Integer-controlled loop avoids floating-point accumulation
  // errors in the loop condition.
  //
  // alpha_k = k * Delta_alpha,
  // k = 1,...,M_alpha
  //
  // Thus:
  // 0 < alpha <= 1

  for (int m = 1; m <= M_alpha; m++)
  {
    // Explicitly force the last candidate to alpha = 1.
    float alpha;

    if (m == M_alpha)
    {
      alpha = 1.0f;
    }
    else
    {
      alpha = m * alpha_step;
    }


    // These quantities depend only on alpha and therefore
    // need to be evaluated once per alpha candidate.

    float theta = PI * alpha * 0.5f;
    float cos_val = cosf(theta);
    float sin_val = sinf(theta);


    // ========================================================
    // STEP 2a:
    // ESTIMATE Rinf AND R0 FOR FIXED alpha
    // ========================================================

    float Rinf_sum = 0.0f;
    float R0_sum = 0.0f;

    for (int k = 0; k < N; k++)
    {
      float Ri = RR[k];
      float Xi = XX[k];
      float fi = ff[k];

      float q = powf(fi / fc, alpha);

      // Eq. for Rinf,i
      float Rinf_i =
          Ri -
          (Xi * cos_val + Xi / q) /
          sin_val;

      // Eq. for R0,i
      float R0_i =
          Ri +
          (Xi * q + Xi * cos_val) /
          sin_val;

      Rinf_sum += Rinf_i;
      R0_sum += R0_i;
    }


    // Average estimates over all N measurement points

    float Rinf_mean = Rinf_sum / (float)N;
    float R0_mean = R0_sum / (float)N;


    // ========================================================
    // STEP 2b:
    // CALCULATE FITTED IMPEDANCE AND MARD
    // ========================================================

    float MARD_R = 0.0f;
    float MARD_X = 0.0f;

    for (int k = 0; k < N; k++)
    {
      float q = powf(ff[k] / fc, alpha);

      // Denominator:
      //
      // |1 + q(cos(theta) + j sin(theta))|^2
      //
      // = 1 + 2*q*cos(theta) + q^2

      float denom =
          1.0f +
          2.0f * q * cos_val +
          q * q;


      // Estimated resistance

      float R_hat =
          Rinf_mean +
          (R0_mean - Rinf_mean) *
          (1.0f + q * cos_val) /
          denom;


      // Estimated positive capacitive reactance:
      //
      // X = -Im{Z} > 0
      //
      // Therefore, NO minus sign is used here.

      float X_hat =
          (R0_mean - Rinf_mean) *
          q * sin_val /
          denom;


      // Pointwise absolute relative differences

      float relative_R =
          100.0f *
          fabsf((RR[k] - R_hat) / RR[k]);

      float relative_X =
          100.0f *
          fabsf((XX[k] - X_hat) / XX[k]);

      MARD_R += relative_R;
      MARD_X += relative_X;
    }


    // Mean absolute relative differences

    MARD_R /= (float)N;
    MARD_X /= (float)N;


    // Total fitting criterion

    float totalError =
        MARD_R + MARD_X;


    // ========================================================
    // STEP 2c:
    // KEEP THE BEST alpha CANDIDATE
    // ========================================================

    if (totalError < minError)
    {
      minError = totalError;

      Rinf_est = Rinf_mean;
      R0_est = R0_mean;
      alpha_est = alpha;

      MARD_R_est = MARD_R;
      MARD_X_est = MARD_X;
    }
  }


  // ==========================================================
  // STEP 3:
  // ESTIMATE C AFTER OPTIMAL alpha HAS BEEN FOUND
  // ==========================================================

  float C_est = NAN;

  if ((R0_est > Rinf_est) && (alpha_est > 0.0f))
  {
    C_est =
        1.0f /
        (
          (R0_est - Rinf_est) *
          powf(2.0f * PI * fc, alpha_est)
        );
  }


  est.Rinf = Rinf_est;
  est.R0 = R0_est;
  est.C = C_est;
  est.alpha = alpha_est;
  est.fc = fc;
  est.MARD_R = MARD_R_est;
  est.MARD_X = MARD_X_est;
  est.totalMARD = minError;

  return est;
}


// ============================================================
// OLED: last estimate
// ============================================================

#if USE_OLED
static void oledShow(float Rinf, float R0, float C, float alpha)
{
  u8g2.clearBuffer();
  u8g2.setFont(u8g2_font_ncenB08_tr);
  u8g2.setCursor(0, 10);  u8g2.print("Rinf= ");  u8g2.print(Rinf, 2);
  u8g2.setCursor(0, 25);  u8g2.print("R0= ");    u8g2.print(R0, 2);
  u8g2.setCursor(0, 40);  u8g2.print("C(nF)= "); u8g2.print(C * 1.0e9f, 3);
  u8g2.setCursor(0, 55);  u8g2.print("Alpha= "); u8g2.print(alpha, 2);
  u8g2.sendBuffer();
}
#endif


// ============================================================
// SETUP
// ============================================================

void setup()
{
  Serial.begin(115200);
  while (!Serial) { ; }
#if USE_OLED
  u8g2.begin();
#endif

  Serial.print("Board: ");    Serial.println(BOARD_DESCRIPTION);
  Serial.print("Build: ");    Serial.print(__DATE__); Serial.print(" "); Serial.println(__TIME__);
  Serial.print("Compiler: "); Serial.println(__VERSION__);
  Serial.println("PROP,dataset,N,alpha_step,M,time_s,Rinf_Ohm,R0_Ohm,C_nF,alpha,fc_Hz");
  Serial.println("CNLS,dataset,start,converged,iterations,model_evals,cost,time_s");
  Serial.println("CNLSBEST,dataset,N,n_starts,total_time_s,best_start,cost,Rinf_Ohm,R0_Ohm,C_nF,alpha");

#if RUN_PROPOSED
  for (int d = 0; d < N_DATASETS; d++)
  {
    const DatasetRef& D = DATASETS[d];
    for (int a = 0; a < N_ALPHA; a++)
    {
      const float step = ALPHA_STEPS[a];
      unsigned long t0 = micros();
      ColeEstimate e = estimateCole(D.RR, D.XX, D.ff, D.N, step);
      unsigned long t = micros() - t0;

      Serial.print("PROP,");
      Serial.print(D.name);                     Serial.print(",");
      Serial.print(D.N);                        Serial.print(",");
      Serial.print(step, 6);                    Serial.print(",");
      Serial.print((int)lroundf(1.0f / step));  Serial.print(",");
      Serial.print(t * 1.0e-6, 6);              Serial.print(",");
      Serial.print(e.Rinf, 4);                  Serial.print(",");
      Serial.print(e.R0, 4);                    Serial.print(",");
      Serial.print(e.C * 1.0e9f, 6);            Serial.print(",");
      Serial.print(e.alpha, 4);                 Serial.print(",");
      Serial.println(e.fc, 3);
#if USE_OLED
      oledShow(e.Rinf, e.R0, e.C, e.alpha);
#endif
    }
  }
#endif

#if RUN_CNLS
  for (int d = 0; d < N_DATASETS; d++)
  {
    const DatasetRef& D = DATASETS[d];
    CnlsResult best = CnlsResult();
    int best_j = -1;
    unsigned long t_total = 0;

    for (int j = 0; j < D.nP0; j++)
    {
      unsigned long t0 = micros();
      CnlsResult r = cnlsFit(D.RR, D.XX, D.ff, D.N, CNLS_WEIGHTING, D.P0[j]);
      if (r.converged && cnlsFinite((double)r.cost) && (best_j < 0 || r.cost < best.cost))
      {
        best = r;
        best_j = j;
      }
      unsigned long t = micros() - t0;
      t_total += t;

      Serial.print("CNLS,");
      Serial.print(D.name);               Serial.print(",");
      Serial.print(j + 1);                Serial.print(",");
      Serial.print(r.converged ? 1 : 0);  Serial.print(",");
      Serial.print(r.iterations);         Serial.print(",");
      Serial.print(r.evals);              Serial.print(",");
      Serial.print((double)r.cost, 9);    Serial.print(",");
      Serial.println(t * 1.0e-6, 6);
    }

    Serial.print("CNLSBEST,");
    Serial.print(D.name);                       Serial.print(",");
    Serial.print(D.N);                          Serial.print(",");
    Serial.print(D.nP0);                        Serial.print(",");
    Serial.print(t_total * 1.0e-6, 6);          Serial.print(",");
    Serial.print(best_j + 1);                   Serial.print(",");
    Serial.print((double)best.cost, 9);         Serial.print(",");
    Serial.print((double)best.Rinf, 4);         Serial.print(",");
    Serial.print((double)(best.Rinf + best.R1), 4); Serial.print(",");
    Serial.print((double)best.C * 1.0e9, 6);    Serial.print(",");
    Serial.println((double)best.alpha, 4);
#if USE_OLED
    oledShow(best.Rinf, best.Rinf + best.R1, best.C, best.alpha);
#endif
  }
#endif

  Serial.println("END");
}

void loop()
{
}
