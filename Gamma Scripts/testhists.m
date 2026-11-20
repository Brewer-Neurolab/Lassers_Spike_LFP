clear;clc;close all;
regs = readvars("C:\BrewerLabResearch\Presentations&Figures\GaussFitFigsASR_HighGamma\byAxonGMMFits_muSort_final.xlsx", 'Range', "B:B");

subregs = ["EC-DG", "DG-CA3", "CA3-CA1", "CA1-EC", "EC-CA3"];

ecdg = find(strcmp(regs,subregs(1))) - 1;
dgca3 = find(strcmp(regs,subregs(2))) - 1;
ca3ca1 = find(strcmp(regs,subregs(3))) - 1;
ca1ec = find(strcmp(regs,subregs(4))) - 1;
ecca1 = find(strcmp(regs,subregs(5))) - 1;

mu1 = readvars("C:\BrewerLabResearch\Presentations&Figures\GaussFitFigsASR_HighGamma\byAxonGMMFits_muSort_final.xlsx", 'Range', "P:P");
std1 = readvars("C:\BrewerLabResearch\Presentations&Figures\GaussFitFigsASR_HighGamma\byAxonGMMFits_muSort_final.xlsx", 'Range', "T:T");
mu1amp = 10.^mu1;
std1amp = 10.^std1;

mu1regs = {mu1amp(ecdg), mu1amp(dgca3), mu1amp(ca3ca1), mu1amp(ca1ec), mu1amp(ecca1)};
std1regs = {std1amp(ecdg), std1amp(dgca3), std1amp(ca3ca1), std1amp(ca1ec), std1amp(ecca1)};

nbins=10;

ax=gca;

figure;
hold on
title("mu1 absolute amplitude probability density histogram");
xlabel("Amplitude")
ylabel("Probability Density");
histogram(mu1amp, nbins, Normalization = "pdf");
xlim(ax, [0 10])
hold off

for i=1:5
    figure;
    histogram(mu1regs{i}, nbins, Normalization = "pdf");
    title("mu1 absolute amplitude probability density histogram for Subregion " + subregs(i));
    xlabel("Amplitude")
    ylabel("Probability Density");
    xlim(ax, [0 10])
    hold off;
end 


figure
hold on
title("std1 absolute amplitude probability density histogram");
xlabel("Amplitude")
ylabel("Probability Density");
histogram(std1amp, nbins, Normalization = "pdf");
xlim(ax, [0 10])
hold off;

for i=1:5
    figure;
    histogram(std1regs{i}, nbins, Normalization = "pdf");
    title("std1 absolute amplitude probability density histogram for Subregion " + subregs(i));
    xlabel("Amplitude")
    ylabel("Probability Density");
    xlim(ax, [0 10])
    hold off;
end 


% figure
% hold on
% title("mu1 probability density histogram");
% xlabel("Log10 Amplitude")
% ylabel("Probability Density");
% histogram(mu1, nbins, Normalization = "pdf");
% hold off

% figure
% hold on
% title("std1 probability density histogram");
% xlabel("Log10 Amplitude")
% ylabel("Probability Density");
% histogram(std1, nbins, Normalization = "pdf");
% hold off

