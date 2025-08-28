#include "MuonAnalyzer.h"
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>
#include <cmath>

MuonAnalyzer::MuonAnalyzer(double angle, double binWidth)
  : fAngle(angle), fBinWidth(binWidth), fNBins(0) {}

MuonAnalyzer::~MuonAnalyzer() {}
// 인스턴스가 생성될 때 각 멤버 변수들을 초기화
// fAngle : Zenith angle, fNBins : 히스토그램 빈 개수, fXmin과 fXmax : 히스토그램의 x축 범위
// 소멸자

TH1D* MuonAnalyzer::makeHistogram(const std::string& csvPath) {
    std::ifstream ifs(csvPath); // csv 파일 열기, 못 열면 빈 히스토그램 반환
    if (!ifs.is_open()) return nullptr;

    // 헤더에서 COINC 찾기, 첫줄을 읽어서 column 이름을 벡터에 저장
    std::string line;
    std::getline(ifs, line);
    std::istringstream hs(line);
    std::vector<std::string> cols;
    std::string token;
    while (std::getline(hs, token, ',')) cols.push_back(token);

    auto it = std::find(cols.begin(), cols.end(), "COINC");
    if (it == cols.end()) return nullptr;
    int idx = std::distance(cols.begin(), it);

    // 데이터 행에서 COINC 값 읽고 히스토그램 채우기
    std::vector<double> data;
    while (std::getline(ifs, line)) {
        std::istringstream ss(line);
        std::string cell;
        double coinc = NAN;
        for (int col = 0; col <= idx; ++col) {
            if (!std::getline(ss, cell, ',')) break;
        }
        try { coinc = std::stod(cell); } catch (...) { continue; }
        if (coinc == 0.0) continue;
        data.push_back(coinc);
    }

    if (data.empty()) return nullptr;

    // 데이터에서 자동 최소/최대
    double xMin = *std::min_element(data.begin(), data.end());
    double xMax = *std::max_element(data.begin(), data.end());

    double epsilon = 0.01 * (xMax - xMin);
    xMax += epsilon;

    fNBins = static_cast<int>(std::ceil((xMax - xMin) / fBinWidth));

    TH1D* h = new TH1D(
        Form("h%.0f", fAngle),
        Form("Zenith_Angle = %.0f#circ;COINC per 600s;Entries", fAngle),
        fNBins, xMin, xMax
    );
    h->Sumw2(); // 에러 계산 활성화

    for (double val : data) h->Fill(val);

    return h;
}

// 히스토그램 가우시안 피팅 및 결과
FitResult MuonAnalyzer::fitGaussian(TH1D* hist) {
    FitResult res{0,0,0,0};

    // 데이터가 있는 bin 찾기
    double xMinFit = hist->GetXaxis()->GetXmin(); // 히스토그램 전체 최소
    double xMaxFit = hist->GetXaxis()->GetXmax(); // 히스토그램 전체 최대

    //함수 범위 살짝 늘리기
    double margin = 0.3 * (xMaxFit - xMinFit);
    // Gaussian 정의 및 fitting
    TF1* gaus = new TF1("gaus", "gaus", xMinFit - margin, xMaxFit + margin);

    hist->Fit(gaus, "RQ"); // R : fit 범위를 함수 정의 범위로 제한
    // Q : 출력 최소화 (quiet)

    res.mean     = gaus->GetParameter(1); // 2번째 parameter
    res.meanErr  = gaus->GetParError(1); // 2번째 parameter의 표준오차
    res.sigma    = gaus->GetParameter(2);
    res.sigmaErr = gaus->GetParError(2);
    res.chi2     = gaus->GetChisquare(); // chi - square
    res.ndf      = gaus->GetNDF(); // number of degrees of freedom

    delete gaus; // 동적 할당한 TF1* gaus 해제
    return res; // 피팅 결과 구조체 res 반환
}
