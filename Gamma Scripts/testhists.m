clear;clc;close all;

mu1 = readvars("C:\BrewerLabResearch\Presentations&Figures\GaussFitFigsASR_HighGamma_curr\byAxonGMMFits_muSort_final.xlsx", 'Range', "O:O");
std1 = readvars("C:\BrewerLabResearch\Presentations&Figures\GaussFitFigsASR_HighGamma_curr\byAxonGMMFits_muSort_final.xlsx", 'Range', "S:S");
mu1amp = 10.^mu1;
std1amp = 10.^std1;

nbins=10;

figure
hold on
title("mu1 probability density histogram");
xlabel("Log10 Amplitude")
ylabel("Probability Density");
histogram(mu1, nbins, Normalization = "pdf");
hold off

figure;
hold on
title("mu1 absolute amplitude probability density histogram");
xlabel("Amplitude")
ylabel("Probability Density");
histogram(mu1amp, nbins, Normalization = "pdf");
hold off

figure
hold on
title("std1 probability density histogram");
xlabel("Log10 Amplitude")
ylabel("Probability Density");
histogram(std1, nbins, Normalization = "pdf");
hold off

figure
hold on
title("std1 absolute amplitude probability density histogram");
xlabel("Amplitude")
ylabel("Probability Density");
histogram(std1amp, nbins, Normalization = "pdf");