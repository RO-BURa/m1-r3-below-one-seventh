# m₁(ℝ³) < 1/7 — 인증서와 검증기

주장: 단위거리를 피하는 ℝ³의 가측집합의 상밀도는 **0.141722637 이하** (< 1/7). 따라서 χ_m(ℝ³) ≥ 8.
인증서 네 개: 두 스케일 0.141722637, 한 스케일 0.142531206, 도함수 항등식 없이 0.142535938 (셋 다 < 1/7), 창 1개 0.146305042.
상태: 기계 검증된 인증서. 수학자 검토는 받지 않음. 자세한 설명은 `m3-density-report.md` (한국어), `m3-note-en.md` (English).
작성일 2026-12-14 (KST). 계산과 문서 작성에 AI Assistant를 사용함.

## 검증만 하려면 (LP 코드 불필요)

필요: Python 3, numpy, python-flint (첫 번째 검증기), mpmath (두 번째 검증기).

```
python3 verify_m3.py cert_m3_twoscale.json          # 약 45초:  ... upper density <= 0.141722637 ... smaller than 1/7
python3 verify_m3_indep.py cert_m3_twoscale.json    # 약 65초:  같은 값, 따로 짠 코드
python3 verify_m3.py cert_m3_main.json              # 약 25초:  0.142531206
python3 verify_m3.py cert_m3_noderiv.json       # 도함수 항등식 없는 인증서: 0.142535938
python3 verify_m3.py cert_m3_single.json        # 창 1개짜리 인증서: 0.146305042
```

1단계(독립집합 위 최댓값)의 세 번째 검사 (C, 128비트 정수):

```
gcc -O2 -o mu_check mu_check.c
python3 dump_window.py cert_m3_main.json 1 w1.txt && ./mu_check w1.txt     # independent sets: 1856041   max Psi: 5172129998
python3 dump_window.py cert_m3_main.json 2 w2.txt && ./mu_check w2.txt     # 143051 / 9996
python3 dump_window.py cert_m3_main.json 3 w3.txt && ./mu_check w3.txt     # 924153 / 21312
```

검증기가 확인하는 명제와 그 유도는 `verify_m3.py` 머리말에 있음.

## 점검 스크립트

```
python3 t_sound3.py cert_m3_main.json 20000      # 실제 집합(FCC 공 채우기)에 대한 건전성 테스트
python3 t_sound3b.py cert_m3_main.json 200000    # 합동류 항 상쇄의 몬테카를로 확인
python3 t_perturb3.py cert_m3_main.json          # 변조한 인증서는 거부되거나 더 나쁜 값이 나와야 함 (약 10분)
python3 conv_galan3.py <Galán의 m1r3_x27.json> g.json && python3 verify_m3.py g.json    # 0.151585374 (그쪽 주장 0.15158538)
python3 conv_tm.py <truth-mines의 derivative-certificate.json> t.json && python3 verify_m3.py t.json   # 0.14843 근처 (약 15분)
```

## 인증서를 다시 만들려면

필요: gcc, scipy. 2코어·7GB 기준 약 1.5시간.

```
./build.sh
python3 run_cert.py "D:6:0,0,0:6:5+D:6:1,0,0:5:5+D:6:1/2,1/2,1/2:27/4:5" 0.1435 0.02 out.json
python3 run_cert.py "D:6:0,0,0:6:5+D:6:1,0,0:5:5+D:6:1/2,1/2,1/2:27/4:5+D:14:0,0,0:6:4" 0.1418 0.02 twoscale.json   # 두 스케일, 약 2시간
python3 run_cert.py "D:6:0,0,0:6:4" 0.1463 0.02 single.json      # 창 1개, 몇 분
M3_NODERIV=1 python3 run_cert.py "D:6:0,0,0:6:5+D:6:1,0,0:5:5+D:6:1/2,1/2,1/2:27/4:5" 0.1430 0.02 noderiv.json   # 도함수 항등식 없이
```

창 지정: `격자:N:중심:반지름²:최대차수` — 격자 D = {q ∈ ℤ³, 좌표 합 짝수}, 점은 q/√N, |q − 중심|² ≤ 반지름².
부동소수 LP는 인증서를 찾는 데만 쓰이고, 결과의 타당성은 검증기만으로 결정됨.

## 파일

| 파일 | 내용 |
|---|---|
| `verify_m3.py`, `verify_m3_indep.py` | 검증기 2개 |
| `mu_check.c`, `dump_window.py` | 1단계의 C 검사 |
| `cert_m3_twoscale.json`, `cert_m3_main.json`, `cert_m3_noderiv.json`, `cert_m3_single.json` | 인증서 |
| `m3.py`, `win3.py`, `enum3.c`, `lat3.py`, `mwin.py`, `cuts3.py`, `cert3.py`, `run_cert.py`, `cert_from_pkl.py` | LP 모델과 인증서 추출 |
| `ipmw.py`, `ipm.py`, `price.c`, `wcols.c`, `build.sh` | 내점법 솔버 |
| `cuts_pool.json` | 컷 배치 풀 (출처와 라이선스는 파일 안 `source`) |
| `t_sound3.py`, `t_sound3b.py`, `t_perturb3.py`, `conv_galan3.py`, `conv_tm.py` | 점검용 |
