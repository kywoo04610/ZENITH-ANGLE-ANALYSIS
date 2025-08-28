#include "MuonAnalyzer.h" // csv 파일을 읽어 히스토그램을 만들고, 가우시안 피팅을 수행하는 사용자 정의 클래스
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <iostream>
#include <vector>
#include <TLatex.h>
#include <TPaveStats.h>
#include <TLegend.h>
#include <algorithm>
#include <cmath>

int main() {
    std::vector<std::string> filenames = {
        "CSMHUNT_12300_2025-8-7_8-2-47.csv",  // 0° // 측정 데이터가 들어있는 CSV 파일 리스트
        "CSMHUNT_12300_2025-8-8_8-4-36.csv",   // 10°
        "CSMHUNT_12300_2025-8-9_8-3-14.csv",   // 20°
        "CSMHUNT_12300_2025-8-10_8-6-39.csv",  // 30°
        "CSMHUNT_12300_2025-8-11_8-3-58.csv",  // 40°
        "CSMHUNT_12300_2025-8-12_8-4-55.csv",  // 50°
        "CSMHUNT_12300_2025-8-13_8-11-5.csv",  // 60°
        "CSMHUNT_12300_2025-8-14_8-6-13.csv",  // 70°
        "CSMHUNT_12300_2025-8-15_8-4-42_142.csv", // 80°
        "CSMHUNT_12300_2025-8-18_8-3-59_142.csv"  // 90°
    };
    std::vector<double> angles = {0, 10, 20, 30, 40, 50, 60, 70, 80, 90}; // 각각의 각도에서 측정한 데이터임을 나타냄

    std::vector<double> means, errs; // 각 각도별로 피팅 후 추출한 means와 errs를 저장할 벡터 선언
    size_t N = filenames.size(); // N은 총 파일/각도 개수 // size_t는 부호 없는 정수 타입, 벡터의 크기를 저장하는 데 사용됨

    // 각 파일과 대응하는 각도를 반복하며 처리
    for (size_t i = 0; i < N; ++i) { 
        double ang = angles[i];
        std::string path = "../data/" + filenames[i];

        // MuonAnalyzer 객체 생성
        MuonAnalyzer analy(ang, 5);  // 각도, bin count, 처음, 끝 (기본값)
        TH1D* hist = analy.makeHistogram(path); // 1차원 히스토그램 클래스 // D는 데이터 타입이 double임을 의미함 // Th1D*은 포인터, hist가 그 히스토그램을 가리킴

        
        // y축 최댓값 여유 추가
        double maxY = hist->GetMaximum();
        hist->SetMaximum(maxY * 1.2); // 최댓값에 20% 여유공간 추가
        auto fr = analy.fitGaussian(hist); // 가우시안 피팅 후 피팅 결과를 반환받음
        // // 변수 선언 시 fr타입을 자동으로 추론함 // fitGaussian()함수가 FitResult 구조체를 반환하고, fr변수에 그 결과가 저장됨
        

        // 히스토그램과 fitting 함수 그리기
        TCanvas* cHist = new TCanvas(Form("cHist_%.0f", ang), Form("Histogram %.0f°", ang), 800, 600);
        hist->Draw("HIST E"); // 막대 + 에러바 동시에
        
        double margin = 0.05 * (hist->GetXaxis()->GetXmax() - hist->GetXaxis()->GetXmin());
        hist->GetXaxis()->SetRangeUser(hist->GetXaxis()->GetXmin() - margin, hist->GetXaxis()->GetXmax() + margin);

        hist->SetLineColor(4); // 선 색깔 (0~49)
        hist->SetLineWidth(1); // 선 굵기 (1이 기본)
        hist->SetMarkerColor(1); // 점 색깔 (0~49)
        hist->SetMarkerStyle(20); // 점 스타일 (1~49)
        hist->SetMarkerSize(1); // 점 사이즈 (1이 기본)
        TF1* gaus = hist->GetFunction("gaus");
        if (gaus) gaus->Draw("same");
        

        // TLatex로 fitting 통계값 출력 (캔버스 좌표를 표기하여 위치를 설정)
        TLatex latex;
        latex.SetNDC(); // 범위를 0~1로 설정
        latex.SetTextSize(0.04); // 글자크기
        latex.SetTextFont(42); // 폰트 종류 (12, 22, 32, 42, 52 ~ 152) 번호로 표기
        latex.DrawLatex(0.47, 0.85, Form("#chi^{2}/ndf = %.2f / %d = %.2f", fr.chi2, fr.ndf, fr.chi2/fr.ndf)); // 좌표 설정 및 텍스트와 값 출력
        
        // 히스토그램 이미지 저장 및 캔버스 삭제(메모리 관리를 위함)
        cHist->SaveAs(Form("hist_%.0f.png", ang));
        delete cHist;

        // 콘솔에 피팅 결과 출력 및 저장
        std::cout << "Angle " << ang 
                  << "° — mean: " << fr.mean << " ± " << fr.meanErr 
                  << ", sigma: " << fr.sigma << " ± " << fr.sigmaErr 
                  << ", chi2/ndf: " << fr.chi2 << "/" << fr.ndf
                  << " = " << (fr.chi2 / fr.ndf) << "\n";

        means.push_back(fr.mean);
        errs.push_back(fr.sigma);
    }

    // 최종 그래프에 TGraphErrors 객체 생성
    std::vector<double> ex(N, 0.0); //x축 에러는 0으로 정함
    TGraphErrors* g = new TGraphErrors(N, angles.data(), means.data(), ex.data(), errs.data()); // N(개수), 각도, 평균값, x축 에러, y축 에러)
    g->SetTitle("Muon Flux vs Zenith Angle (mean#pm 1#sigma); Degree[#circ]"); // 그래프제목;가로축;세로축  // #sigma, #pm
    g->SetMarkerStyle(20); // 점 스타일 설정 (1~49)
    g->SetMarkerColor(1); // 점 색깔 설정 (0~49)
    g->SetMarkerSize(1); // 점 크기 설정 (1이 기본)
    g->SetLineColor(4); // 선 색깔 설정 (0~49)
    g->SetLineWidth(1); // 선 두께 설정 (1이 기본)

    // 최종 그래프 x축 범위에 여유 공간 추가
    double xmin = *std::min_element(angles.begin(), angles.end());
    double xmax = *std::max_element(angles.begin(), angles.end());
    double margin = 0.05 * (xmax - xmin); // 5% 여유공간
    g->GetXaxis()->SetLimits(xmin - margin, xmax + margin);

    // 캔버스 생성 후 그래프 그리기
    TCanvas* c = new TCanvas("cFlux", "Flux vs Angle", 800, 600);
    g->Draw("ALPE"); // A : 축, L : 선, P : 점, E : 에러바

    TLegend* legend = new TLegend(0.6, 0.7, 0.9, 0.9); // 그래프 오른쪽 위에 범례 생성, 좌표로 설정
    legend->SetBorderSize(1); // 1이 기본 테두리 표기
    legend->SetFillColor(0); // 색깔 설정
    legend->AddEntry(g, "Mean COINC", "lp"); // (그래프 객체, 텍스트, 선과 점)
    legend->AddEntry(g, "Std Dev of each histogram", "lep"); // (그래프 객체, 텍스트, 선 에러바 점)
    legend->Draw();

    // 결과 이미지 저장 및 메모리 해제
    c->SaveAs("flux_vs_angle.png");
    delete c;

    // 코사인 제곱 피팅
    TF1* cos2func = new TF1("cos2func",
                            "[0]*cos(x*pi/180.0)^2 + [1]",
                            0, 90);
    cos2func->SetParameter(1, 0);
    g->Fit(cos2func, "R");

    double A = cos2func->GetParameter(0);
    double B = cos2func->GetParameter(1);

    double chi22 = cos2func->GetChisquare();
    int ndf = cos2func->GetNDF();
    double chi2ndf = chi22 / ndf;

    TCanvas* cFit = new TCanvas("cFit", "Flux vs Angle with cos^2 fit", 800, 600);
    g->SetTitle("Muon Flux vs Fitting (cos^{2}#theta fit); Degree[#circ]");
    g->Draw("ALPE");
    cos2func->SetLineColor(2);
    cos2func->SetLineWidth(2);
    cos2func->Draw("same");

    TLegend* legendFit = new TLegend(0.5, 0.6, 0.9, 0.9);
    legendFit->SetBorderSize(1);
    legendFit->SetFillColor(0);
    legendFit->AddEntry(g, "Mean COINC", "lp");
    legendFit->AddEntry(g, "Std Dev of each histogram", "lep");
    legendFit->AddEntry(cos2func, Form("Amplitude=%.2f, Offset=%.2f", A, B), "l");
    legendFit->Draw();

    TLatex latex2;
    latex2.SetNDC();
    latex2.SetTextSize(0.04);
    latex2.SetTextAlign(33); // 오른쪽 위
    latex2.DrawLatex(0.48, 0.87, Form("#chi^{2}/ndf = %.2f / %d = %.2f", chi22, ndf, chi2ndf));
    cFit->SaveAs("flux_vs_angle_with_fit.png");
    delete cFit;

    std::cout << ">> Saved all histograms and flux_vs_angle.png / flux_vs_angle_with_fit.png\n";
    std::cout << "Cos^2 fit parameter [0] = " << A << "\n";
    std::cout << "Cos^2 fit parameter [1] = " << B << "\n";

    return 0;
}