// C++ 클래스와 관련 구조체 선언을 포함
// 헤더 파일

#pragma once // 중복 선언 방지

#include <string> // C++ 표준 문자열 클래스
#include <TH1D.h> // ROOT Library의 1차원 히스토그램의 클래스 정의
#include <TF1.h> // ROOT Library의 함수 객체 클래스 정의 (fitting 등)

// FitResult 구조체 : 가우시안 피팅 결과를 담을 데이터 구조체
struct FitResult {
    double mean; // 평균
    double meanErr; // 평균의 오차
    double sigma; // 가우스 표준편차
    double sigmaErr; // 표준편차의 오차
    double chi2; // 피팅의 카이제곱 값
    int    ndf; // 자유도
};

class MuonAnalyzer {
public:
    // 생성자: 이 객체가 분석할 Zenith angle
    MuonAnalyzer(double angle, double binWidth); // 각도, 빈 width, 최소, 최대
    ~MuonAnalyzer(); // 각도, bin 개수, 히스토그램 x축 범위를 받고 객체 초기화

    // CSV 읽어서 히스토그램 생성
    TH1D* makeHistogram(const std::string& csvPath);

    // 히스토그램에 Gaussian fitting → 결과 구조체 반환
    FitResult fitGaussian(TH1D* hist);

private:
    double fAngle; // Zenith angle
    double fBinWidth; // bin 폭
    int    fNBins; // bin 개수(내부적으로 계산됨)
};
