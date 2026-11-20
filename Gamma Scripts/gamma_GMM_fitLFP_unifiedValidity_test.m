%% Setup
clear
clc
close all

saveDir="C:\BrewerLabResearch\GitHub\Lassers_Spike_LFP\Gamma Scripts";

parent_axons_dir="C:\BrewerLabResearch\OneDrive_1_7-16-2025\downsampled tunnels\ASR\Low_Gamma"; %Change b/w low and high gamma
axons_dir=dir(parent_axons_dir);
axons_folders=string({axons_dir.name});
axons_folders=axons_folders([axons_dir.isdir]);
axons_folders=axons_folders(3:end);

figOutDir = "C:\BrewerLabResearch\Presentations&Figures\GaussFitFigsASR_LowGamma"; %Change b/w low and high gamma
if ~isfolder(figOutDir), mkdir(figOutDir); end
% ==========================================================================

parent_wells_dir="C:\BrewerLabResearch\OneDrive_1_7-16-2025\Well Spikes 5SD Min";
wells_dir=dir(parent_wells_dir);
wells_folders=string({wells_dir.name});
wells_folders=wells_folders([wells_dir.isdir]);
wells_folders=wells_folders(3:end);

axon_spikes=load("C:\BrewerLabResearch\OneDrive_1_7-16-2025\18-Apr-2023_A\allregion_unit_matched_cleaned.mat");
axon_spikes=axon_spikes.allregion_unit_matched_stim;

interRegions=["EC-DG","DG-CA3","CA3-CA1","CA1-EC","EC-CA3"];
subregions=["EC","DG","CA3","CA1"];
ff_axon_tbl=table();

row=1;
for fi=1:length(axon_spikes)
    for nelec=1:height(axon_spikes{fi})
        % if ~isempty(axon_spikes{fi}.up_ff{nelec}) | (~isempty(axon_spikes{fi}.up_fb{nelec}) & axon_spikes{fi}.Subregion(nelec)=="CA1-EC")
        if ~isempty(axon_spikes{fi}.up_ff{nelec}) | ~isempty(axon_spikes{fi}.up_fb{nelec})
            ff_axon_tbl.fi(row)=fi;
            ff_axon_tbl.Subregion(row)=axon_spikes{fi}.Subregion(nelec);
            ff_axon_tbl.interRegi(row)=find(interRegions==axon_spikes{fi}.Subregion(nelec));
            electrodes=axon_spikes{fi}.("Electrode Pairs")(nelec);
            electrodes=split(electrodes,{'-'});
            ff_axon_tbl.Electrode(row)=electrodes(1);
            tunnelReg=split(axon_spikes{fi}.Subregion(nelec),{'-'});
            ff_axon_tbl.FFReg(row)=tunnelReg(2);
            ff_axon_tbl.subi(row)=find(subregions==tunnelReg(2));

            % if isempty(axon_spikes{fi}.up_ff{nelec}) & ~isempty(axon_spikes{fi}.up_fb{nelec}) & axon_spikes{fi}.Subregion(nelec)=="CA1-EC"
            %     ff_axon_tbl.Subregion(row)="EC-CA1";
            %     ff_axon_tbl.FFReg(row)="CA1";
            %     ff_axon_tbl.subi(row)=4;
            % end

            row=row+1;
        end
    end
end

%3.5 SD
% well_spike_dyn=load("D:\Brewer lab data\Slow Oscillation 4 Chamber 5 Tunnel Arrays\4x 210715 210806\1\Well Spikes\well_spike_dynamics_table_hfs_3-5.mat");

%5SD
well_spike_dyn=load("C:\BrewerLabResearch\OneDrive_1_7-16-2025\Well Spikes 5SD Min\well_spike_dynamics_table_hfs.mat");

well_spike_dyn=well_spike_dyn.well_spike_dynamics_table;

% all_reg=[interRegions,"EC-CA1"];
all_reg=[interRegions];
%all_reg=["EC-DG"];
% ===== Global figure settings (used by every plot) =====
FIG = struct();
FIG.ampXLim        = [0.1 1000];                    % uV
FIG.ampXTicks      = [0.1 1 10 100 1000];
FIG.ampXTickLabels = ["0.1","1","10","100","1000"];
FIG.fontScale      = 1.5;                             % 2 = double all font sizes

%% Get hilbert amps of each axon

clc

%testing range
testing_idx=[find(ff_axon_tbl.Subregion=="CA3-CA1")]';

LFPTable=ff_axon_tbl;

for nFF=1:height(ff_axon_tbl)
    data=load(fullfile(parent_axons_dir,axons_folders(ff_axon_tbl.fi(nFF)),ff_axon_tbl.Electrode(nFF)+".mat"));
    % re_fs=data.re_fs;
    re_fs=1000;
    fs=25000;
    data=data.filtered_data;
    t_rec=300;
    re_t=0:1/re_fs:t_rec-(1/re_fs);
    t=0:1/fs:t_rec-(1/fs);

    % plot axon data tagged
    thresh_mult=1;

    %define max number of samples for combining LFPs
    nsamples_combine_thresh=(1/100)*re_fs*3; %Change b/w low and high gamma
    % nsamples_combine_thresh=[];

    %define min lfp length as 2x shortest gamma cycle
    minLFPCycles=2; %default 2
    minLFPLength=(1/100)*minLFPCycles*re_fs; %Change b/w low and high gamma

    [LFPEndPts,LFPAmplitude,LFPHilbert]=identify_lfps(data,re_fs,t_rec,thresh_mult,minLFPLength,minLFPCycles,nsamples_combine_thresh);
    LFPAngles=wrapTo360(angle(LFPHilbert)*(180/pi));

    % ===== EDIT 2: strip zero / non-finite envelope samples. log10(0) = -Inf
    %               breaks logspace, histcounts and fitgmdist. Harmless for
    %               theta, but gamma envelopes do hit exact zeros.
    LFPAmplitude = LFPAmplitude(isfinite(LFPAmplitude) & LFPAmplitude > 0);
    % Keep every LFP cell in the same orientation.
    LFPAmplitude = LFPAmplitude(:);
    % ======================================================================

    LFPTable.LFP{nFF}=LFPAmplitude;
    disp(nFF+"/"+height(ff_axon_tbl))
end

% Identify rows containing usable LFP amplitude data.
hasLFP = false(height(LFPTable),1);

for r = 1:height(LFPTable)
    hasLFP(r) = ...
        ~isempty(LFPTable.LFP{r}) && ...
        isnumeric(LFPTable.LFP{r}) && ...
        any(isfinite(LFPTable.LFP{r}) & LFPTable.LFP{r} > 0);
end

processedRows = find(hasLFP);

fprintf('Usable LFP data: %d/%d electrode pairs\n', ...
    numel(processedRows),height(LFPTable));

if isempty(processedRows)
    error('No usable LFP amplitude data were extracted.');
end

% Create one robust global amplitude range for later sections.
allAmplitudes = vertcat(LFPTable.LFP{processedRows});
allAmplitudes = allAmplitudes( ...
    isfinite(allAmplitudes) & allAmplitudes > 0);

globalAmpRange = [min(allAmplitudes),max(allAmplitudes)];

%% get average histograms of each and fit gaussian
close all
avgAmpOverThresh=[];
sdAmpOverThresh=[];
lfpPropsTbl=table();
row=1;
axonsCounted=0;
fitVec=[];
for i=1:length(all_reg)
    figure
    regRows = find(LFPTable.Subregion == all_reg(i) & hasLFP);
    if isempty(regRows)
        warning('%s has no usable LFP data; skipping.',all_reg(i));
        continue
    end
    axonsCounted=axonsCounted+length(regRows);
    disp(axonsCounted+"/"+height(LFPTable))
    %ampRange=[min(cell2mat(LFPTable.LFP(regRows)),[],"all"),max(cell2mat(LFPTable.LFP(regRows)),[],"all")];
    regionAmplitudes = vertcat(LFPTable.LFP{regRows});
    regionAmplitudes = regionAmplitudes( ...
        isfinite(regionAmplitudes) & regionAmplitudes > 0);

    ampRange = [min(regionAmplitudes),max(regionAmplitudes)];
    binEdges=logspace(log10(ampRange(1)),log10(ampRange(2)),101);
    ampPts=[];
    cdfPts=[];
    axonNames=string();
    for naxons=1:length(regRows)
        % OLD: figure; pts=histogram(LFPTable.LFP{regRows(naxons)},binEdges);
        % figure; mycdf=histogram(...,"Normalization","cdf");
        ampPts(naxons,:) = histcounts(LFPTable.LFP{regRows(naxons)}, binEdges);
        cdfPts(naxons,:) = histcounts(LFPTable.LFP{regRows(naxons)}, binEdges, 'Normalization','cdf');
        % ampPts(naxons,:)=pts.BinCounts;
        % cdfPts(naxons,:)=mycdf.Values;
        axonNames(naxons)="FID "+LFPTable.fi(regRows(naxons))+" "+LFPTable.Electrode(regRows(naxons));
    end

    myColors=distinguishable_colors(size(ampPts,1),{'w','r','k'});
    % myColors=[myColors,repmat(0.5,[size(myColors,1),1])];

    plot(10.^convert_edges_2_centers(log10(binEdges)),ampPts,'LineWidth',1)
    ax1=gca;
    applyAmpAxis(ax1,FIG);
    ax1.ColorOrder=myColors;
    xlabel("Amplitude (uV)")
    ylabel("Count")

    meanPts=mean(ampPts,1);
    sdPts=std(ampPts,[],1);
    % plot(convert_edges_2_centers(log(binEdges)),meanPts,'k')
    % hold on
    % errorbar(convert_edges_2_centers(log(binEdges)),meanPts,sdPts)
    f=fit(convert_edges_2_centers(log(binEdges))',meanPts','gauss1');
    fitvals=f(convert_edges_2_centers(log(binEdges))');
    fitVec{i}=f;

    % ===== EDIT 3: stash the per-region bin edges + fit values so the new
    %               electrode-axon-pair figure cell can reproduce these curves
    %               without recomputing the fit.
    regBinEdges{i} = binEdges;
    regFitVals{i}  = fitvals;
    % ======================================================================

    figure
    plot(exp(convert_edges_2_centers(log(binEdges)))',fitvals,'r--')
    hold on

    plot(exp(convert_edges_2_centers(log(binEdges)))',meanPts,'k-.')
    errorbar(exp(convert_edges_2_centers(log(binEdges)))',meanPts,sdPts,'Color','k','LineStyle','none')
    hold off

    ax2=gca;
    applyAmpAxis(ax2,FIG);
    xlim(ampRange)

    mu=f.b1;
    sigma=f.c1/sqrt(2);

    m=exp(mu+(sigma^2/2));
    v=exp(2*mu+sigma^2)*(exp(sigma^2)-1);
    ampThreshold = m+2*sqrt(v);
    xline(ax1,ampThreshold)
    legend(ax1,axonNames)
    xline(ax2,ampThreshold)

    % ===== EDIT 4: clamp last_bin. If ampThreshold lands past the final edge (common
    %               in high gamma, short tail) last_bin(1) errored on empty.
    % last_bin=find(binEdges>ampThreshold);
    % last_bin=last_bin(1);
    last_bin=find(binEdges>ampThreshold);
    if isempty(last_bin)
        last_bin = numel(binEdges)-1;
    else
        last_bin = last_bin(1);
    end
    last_bin = min(last_bin, size(ampPts,2));
    % ======================================================================

    title(ax1,all_reg(i)+" "+sum(any(ampPts(:,last_bin:end),2))+"/"+size(ampPts,1))

    figure
    hold on
    % plot(10.^convert_edges_2_centers(log10(binEdges)),ampPts,'LineWidth',4,'Color',[0,0,0,0.5])
    for ncolors=1:size(myColors,1)
        plot(10.^convert_edges_2_centers(log10(binEdges)),ampPts(ncolors,:),'LineWidth',4,'Color',[myColors(ncolors,:)])
    end

    plot(exp(convert_edges_2_centers(log(binEdges)))',fitvals,'r--','LineWidth',6)
    % plot(exp(convert_edges_2_centers(log(binEdges)))',fitvals*1.02,'k','LineWidth',2)
    % plot(exp(convert_edges_2_centers(log(binEdges)))',fitvals*0.98,'k','LineWidth',2)
    area(exp(convert_edges_2_centers(log(binEdges)))',fitvals,'FaceColor','r','FaceAlpha',0.25,'EdgeColor','none')
    xlabel("Amplitude (uV)")
    ylabel("Count")
    hold off

    ax3=gca;
    applyAmpAxis(ax3,FIG);
    % ax3.ColorOrder=myColors;
    xl=xlim;
    yl=ylim;
    % ylim([0,10^3])
    axis square
    l=legend(ax3,[axonNames,"Gauss Fit"]);
    l.AutoUpdate="off";
    xline(ax3,ampThreshold,'LineWidth',4,'Color','k','LineStyle','--')
    % title(ax3,all_reg(i)+" "+sum(any(ampPts(:,last_bin:end),2))+"/"+size(ampPts,1))
    % title(ax3,all_reg(i)+" "+size(ampPts,1))
    t=text(0.025,0.95,ax3,all_reg(i)+" "+"n="+size(ampPts,1),'Units','normalized','FontSize',30);
    set(ax3,"FontSize",28)
    box on
    ax3.LineWidth=4;
    yticks(linspace(0,30000,16))

    ampWeightCount=ampPts.*10.^convert_edges_2_centers(log10(binEdges));
    %
    % avgAmpOverThresh(i)=(mean(ampPts(any(ampPts(:,last_bin:end),2),last_bin:end),"all"));
    % sdAmpOverThresh=(std(ampPts(any(ampPts(:,last_bin:end),2),last_bin:end),[],"all"));
    axonsAboveThresh=find(any(ampPts(:,last_bin:end),2));
    for naxons=1:length(axonsAboveThresh)
        lfpPropsTbl.Subregion(row)=all_reg(i);
        lfpPropsTbl.AxonName(row)=axonNames(axonsAboveThresh(naxons));
        lfpPropsTbl.countIntegration(row)=sum(ampPts(axonsAboveThresh(naxons),last_bin:end));
        lfpPropsTbl.sIntegration(row)=sum(ampPts(axonsAboveThresh(naxons),last_bin:end))/re_fs;
        lfpPropsTbl.ampIntegration(row)=sum(ampWeightCount(axonsAboveThresh(naxons),last_bin:end));
        row=row+1;
    end

    figure
    hold on
    % plot(10.^convert_edges_2_centers(log10(binEdges)),ampPts,'LineWidth',4,'Color',[0,0,0,0.5])
    for ncolors=1:size(myColors,1)
        plot(10.^convert_edges_2_centers(log10(binEdges)),cdfPts(ncolors,:),'LineWidth',4,'Color',[myColors(ncolors,:)])
    end

    % regioncdf=histcounts([LFPTable.LFP{regRows}],binEdges,"Normalization","cdf");
    regionAmplitudes = vertcat(LFPTable.LFP{regRows});
    regioncdf = histcounts(regionAmplitudes,binEdges, "Normalization","cdf");
    plot(10.^convert_edges_2_centers(log10(binEdges)),regioncdf,'r--','LineWidth',8)

    % plot(exp(convert_edges_2_centers(log(binEdges)))',fitvals,'r--','LineWidth',6)
    % plot(exp(convert_edges_2_centers(log(binEdges)))',fitvals*1.02,'k','LineWidth',2)
    % plot(exp(convert_edges_2_centers(log(binEdges)))',fitvals*0.98,'k','LineWidth',2)
    % area(exp(convert_edges_2_centers(log(binEdges)))',fitvals,'FaceColor','r','FaceAlpha',0.25,'EdgeColor','none')
    xlabel("Amplitude (uV)")
    ylabel("Count")
    hold off

    ax4=gca;
    applyAmpAxis(ax4,FIG);
    % ax4.YScale="log";
    % ax3.ColorOrder=myColors;
    ylim([0.1,Inf])
    xl=xlim;
    yl=ylim;
    % ylim([0,10^3])
    axis square
    l=legend(ax4,axonNames);
    l.AutoUpdate="off";
    xline(ax4,ampThreshold,'LineWidth',4,'Color','k','LineStyle','--')
    % title(ax3,all_reg(i)+" "+sum(any(ampPts(:,last_bin:end),2))+"/"+size(ampPts,1))
    % title(ax3,all_reg(i)+" "+size(ampPts,1))
    t=text(0.025,0.95,ax4,all_reg(i)+" "+"n="+size(ampPts,1),'Units','normalized','FontSize',30);
    set(ax4,"FontSize",28)
    box on
    ax4.LineWidth=4;
    yticks(linspace(0,30000,16))

end

% calculate means
ampMeanTab=table();
for i=1:length(all_reg)
    ampMeanTab.subregion(i)=all_reg(i);
    ampMeanTab.mean(i)=mean(log10(lfpPropsTbl.ampIntegration(lfpPropsTbl.Subregion==all_reg(i))));
    ampMeanTab.sd(i)=std(log10(lfpPropsTbl.ampIntegration(lfpPropsTbl.Subregion==all_reg(i))));
    ampMeanTab.min(i)=ampMeanTab.mean(i)-(2*ampMeanTab.sd(i));
    ampMeanTab.max(i)=ampMeanTab.mean(i)+(2*ampMeanTab.sd(i));
    ampMeanTab.n(i)=sum(lfpPropsTbl.Subregion==all_reg(i));
    ampMeanTab.meanCount(i)=mean(lfpPropsTbl.countIntegration(lfpPropsTbl.Subregion==all_reg(i)));
    %remove outliers +/- 2SD
    % lfpPropsTbl(lfpPropsTbl.Subregion==all_reg(i) & (lfpPropsTbl.ampIntegration<=10^ampMeanTab.min(i) | lfpPropsTbl.ampIntegration>=10^ampMeanTab.max(i)),:)=[];
    % remove integrations less than 50000
    % lfpPropsTbl(lfpPropsTbl.Subregion==all_reg(i) & lfpPropsTbl.ampIntegration<=50000,:)=[];
    % remove time less than 5 seconds
    lfpPropsTbl(lfpPropsTbl.Subregion==all_reg(i) & lfpPropsTbl.sIntegration<=30,:)=[];
end

%new means
newAmpMeanTab=table();
for i=1:length(all_reg)
    newAmpMeanTab.subregion(i)=all_reg(i);
    newAmpMeanTab.mean(i)=mean(log10(lfpPropsTbl.ampIntegration(lfpPropsTbl.Subregion==all_reg(i))));
    newAmpMeanTab.sd(i)=std(log10(lfpPropsTbl.ampIntegration(lfpPropsTbl.Subregion==all_reg(i))));
    newAmpMeanTab.min(i)=newAmpMeanTab.mean(i)-(2*newAmpMeanTab.sd(i));
    newAmpMeanTab.max(i)=newAmpMeanTab.mean(i)+(2*newAmpMeanTab.sd(i));
    newAmpMeanTab.n(i)=sum(lfpPropsTbl.Subregion==all_reg(i));
    newAmpMeanTab.meanCount(i)=mean(lfpPropsTbl.countIntegration(lfpPropsTbl.Subregion==all_reg(i)));
end

%
regCats=categorical(all_reg);
regCats=reordercats(regCats,all_reg);
figure
bar(regCats,newAmpMeanTab.mean)
hold on
errorbar(regCats,newAmpMeanTab.mean,newAmpMeanTab.sd./sqrt(newAmpMeanTab.n),'LineStyle','none','Color','k')
hold off
% ===== EDIT 5: hard-coded ylim was tuned for theta and hides gamma data.
% ylim([5,7])
ylim('auto')
% ======================================================================
ylabel("Log_{10} Amplitude Integration")
axis square
set(gca,"FontSize",28)

% Double fonts on every figure produced by this section
figs = findall(groot,'Type','figure');
for k = 1:numel(figs), scaleFigureFonts(figs(k),FIG.fontScale); end

% %% Stats calc
% y=log10(lfpPropsTbl.ampIntegration);
% g={lfpPropsTbl.Subregion};
% 
% [p,tbl,stats]=anovan(y,g);
% [c,m]=multcompare(stats,'CriticalValueType','hsd');
% 
% figure
% bar(regCats,m(:,1),'FaceColor','#75ebeb')
% hold on
% errorbar(regCats,m(:,1),m(:,2),'LineStyle','none','Color','k','LineWidth',3)
% hold off
% ylim([5,8])
% % ylabel("Log_{10} Amplitude Integration")
% ylabel("Mean Amplitude Integral x10^6")
% yticks(0:1:10)
% yticklabels(10.^(0:1:10)./10^6)
% axis square
% set(gca,"FontSize",28)
% ax=gca;
% ax.YAxis.MinorTick="on";
% ax.YAxis.MinorTickValues=0:0.2:10;
% box on
% ax.LineWidth=4;
% ax.TickLength=[0.05,0.025];

%% Gaussian Mixture Model (K = 2 or 3, plus tail-density rule)
close all
rng('default')

P = struct();
P.minMu2_uV       = 10^1.2;     % same floor for low and high gamma
P.minMu2_log      = log10(P.minMu2_uV);
P.seedMu1         = 0.3;%0.1; %Change b/w low and high gamma
P.seedSD1         = 0.3;%0.35; %Change b/w low and high gamma
P.minWeight2      = 0.01;
P.minCount2       = 50;
P.minSeparation   = 2;      % mu2 > muNoise + minSeparation*SDnoise
P.minDeltaBIC     = 10;
P.requireBoundary = true;
P.fitMaxN         = 30000;
P.nReplicates     = 5;     % lower to 5 if K=3 makes the run too slow
P.maxK            = 3;      % 2 noise Gaussians + 1 signal Gaussian
P.tailMinDensity  = 0.10;   % "meaningful" pdf above the floor
P.tailMinFraction = 0.50;   % "most of the region"
P.tailMinFractionLow = 0.35;   % weaker bin rule, allowed only...
P.tailMinMass        = 0.03;   % ...if >= 3% of samples are above the floor
P.gmmMinTailFrac = 0.20;   % any fitted pass needs >= 20% dense tail bins
P.tailEndDensity  = 0.01;   % tail region ends at last bin with pdf >= this
P.minTailBins     = 3;
P.tailRequireSeparation = false;
P.requireTailForK3      = true;
P.allowEmpiricalTail    = true;
P.clearOldFigures = true;   % logic changed, so clear stale PNGs
options = statset('MaxIter',500,'TolFun',1e-6);

if P.clearOldFigures
    delete(fullfile(figOutDir,"GMM *.png"));
end

ampRange = globalAmpRange;
binEdges = logspace(log10(ampRange(1)),log10(ampRange(2)),101);
edgesLog = log10(binEdges);
% ===== Shared y-axis for all probability density figures =====
P.pdfYLimManual = [0 2];     % e.g. [0 2] to force a fixed range; [] = automatic
P.pdfTickStep   = 0.2;     % e.g. 0.2 to force a tick step; [] = automatic

if isempty(P.pdfYLimManual)
    pdfMax = 0;
    for r = processedRows(:)'
        xr = log10(LFPTable.LFP{r}(:));
        xr = xr(isfinite(xr));
        if isempty(xr), continue; end
        pdfMax = max(pdfMax, max(histcounts(xr,edgesLog,'Normalization','pdf')));
    end
    P.pdfYLim = [0, 1.1*pdfMax];
else
    P.pdfYLim = P.pdfYLimManual;
end

if isempty(P.pdfTickStep)
    % about 6-10 ticks with a step of 1, 2 or 5 x 10^n
    rawStep = P.pdfYLim(2)/8;
    mag  = 10^floor(log10(rawStep));
    cand = [1 2 5 10]*mag;
    P.pdfTickStep = cand(find(cand >= rawStep,1));
end
P.pdfYLim(2) = ceil(P.pdfYLim(2)/P.pdfTickStep)*P.pdfTickStep;
P.pdfYTicks  = 0:P.pdfTickStep:P.pdfYLim(2);
fprintf('Shared PDF y-axis: [0 %.3g], tick step %.3g\n',P.pdfYLim(2),P.pdfTickStep);
P.FIG = FIG;   % plotGmmDiagnostic only receives P

gofTable = LFPTable(:,1:6);
nRows = height(gofTable);

numVars = ["nSamples","maxAmplitude_uV","muK1","sdK1","BIC1", ...
    "NegativeLogLikelihood","BIC2","deltaBIC","nComponents", ...
    "mu1","mu2","sigma1","sigma2","std1","std2","weights1","weights2", ...
    "ampUnweighted1","ampUnweighted2","ampWeighted1","ampWeighted2", ...
    "boundary","sepInSD1","ashmanD","n2Est", ...
    "tailFracDense","tailEnd","nAboveFloor", ...
    "muNoise","sdNoise","wNoise", ...
    "integrationCut","integration_log10","integration","percentIntegrated", ...
    "nMu1","nMu2","ttest_h","ttest_p","ttest_negLog10P"];
for vn = numVars, gofTable.(char(vn)) = nan(nRows,1); end

logVars = ["thresholdPass","hasBoundary","bicPass","wPass","sepPass", ...
    "tailPass","gmmValid","tailValid","mu2Valid","plotMu2","ttestPerformed"];
for vn = logVars, gofTable.(char(vn)) = false(nRows,1); end

gofTable.fitStatus      = repmat("not_processed",nRows,1);
gofTable.fitSource      = repmat("",nRows,1);
gofTable.validBy        = repmat("none",nRows,1);
gofTable.failedCriteria = repmat("",nRows,1);
gofTable.minMu2_log     = repmat(P.minMu2_log,nRows,1);
gofTable.gmm    = cell(nRows,1);
gofTable.myData = cell(nRows,1);

for i = 1:numel(processedRows)
    r = processedRows(i);
    name = gofTable.Subregion(r)+" FID "+gofTable.fi(r)+" "+gofTable.Electrode(r);

    myData = log10(LFPTable.LFP{r}(:));
    myData = myData(isfinite(myData));
    N = numel(myData);
    gofTable.myData{r} = myData;
    gofTable.nSamples(r) = N;
    gofTable.maxAmplitude_uV(r) = 10^max(myData);

    if N < 2*P.minCount2
        gofTable.fitStatus(r) = "too_few_samples";
        gofTable.failedCriteria(r) = "too few samples";
        continue
    end

    regValue = max(1e-10,1e-6*var(myData,1));

    % K = 1: reference model and noise-only description
    xFit = myData;
    if N > P.fitMaxN
        xFit = myData(round(linspace(1,N,P.fitMaxN)));   % every ~10th sample
    end
    gmm1 = fitgmdist(myData,1,'Options',options,'RegularizationValue',regValue);
    muK1 = gmm1.mu;  sdK1 = sqrt(gmm1.Sigma);
    gofTable.muK1(r) = muK1; gofTable.sdK1(r) = sdK1; gofTable.BIC1(r) = gmm1.BIC;

    % Tail-density test on the same bins drawn in the figure
    T = tailDensityCheck(myData,edgesLog,P);
    gofTable.tailPass(r)      = T.pass;
    gofTable.tailFracDense(r) = T.fracDense;
    gofTable.tailEnd(r)       = T.tailEnd;
    gofTable.nAboveFloor(r)   = T.nAbove;

    % K = 2..maxK candidates (+ empirical fallback); one is selected
    [M,C] = selectSignalModel(myData,gmm1.BIC,T,P,options,regValue);

    if isempty(M)
        gofTable.fitStatus(r) = "fit_failed";
        gofTable.failedCriteria(r) = "all K>=2 fits failed";
        gofTable.muNoise(r) = muK1; gofTable.sdNoise(r) = sdK1; gofTable.wNoise(r) = 1;
        [fig,drew] = plotGmmDiagnostic(myData,edgesLog,name,[],[],muK1,sdK1,T,P);
    else
        gofTable.fitStatus(r)   = "fitted";
        gofTable.fitSource(r)   = M.src;
        gofTable.nComponents(r) = M.K;
        gofTable.gmm{r}         = M.gmm;
        gofTable.NegativeLogLikelihood(r) = M.nll;
        gofTable.BIC2(r)     = M.bic;              % BIC of the selected model
        gofTable.deltaBIC(r) = gmm1.BIC - M.bic;

        % Statistics are stored whether the row passes or fails
        gofTable.mu1(r) = M.muN;   gofTable.std1(r) = M.sdN;
        gofTable.sigma1(r) = M.sdN^2; gofTable.weights1(r) = M.wN;
        gofTable.mu2(r) = M.mu2;   gofTable.std2(r) = M.sd2;
        gofTable.sigma2(r) = M.sd2^2; gofTable.weights2(r) = M.w2;
        gofTable.ampUnweighted1(r) = 1/sqrt(2*pi*M.sdN^2);
        gofTable.ampUnweighted2(r) = 1/sqrt(2*pi*M.sd2^2);
        gofTable.ampWeighted1(r)   = M.wN*gofTable.ampUnweighted1(r);
        gofTable.ampWeighted2(r)   = M.w2*gofTable.ampUnweighted2(r);
        gofTable.boundary(r) = M.bnd;
        gofTable.sepInSD1(r) = (M.mu2-M.muN)/M.sdN;
        gofTable.ashmanD(r)  = sqrt(2)*abs(M.mu2-M.muN)/sqrt(M.sdN^2+M.sd2^2);
        gofTable.n2Est(r)    = M.w2*N;
        gofTable.nMu1(r) = sum(abs(myData-M.muN) < 2*M.sdN);
        gofTable.nMu2(r) = sum(abs(myData-M.mu2) < 2*M.sd2);

        % Integration cut: model boundary, or the floor if passed by the tail rule
        cut = M.bnd;
        if ~isfinite(cut) && C.valid, cut = P.minMu2_log; end
        gofTable.integrationCut(r) = cut;
        if isfinite(cut)
            above = myData > cut;
            gofTable.integration_log10(r) = sum(myData(above));
            gofTable.integration(r)       = sum(10.^myData(above));
            gofTable.percentIntegrated(r) = 100*mean(above);
            if sum(above) > 1 && sum(~above) > 1
                [h,p] = ttest2(myData(~above),myData(above),'Vartype','unequal');
                gofTable.ttest_h(r) = h; gofTable.ttest_p(r) = p;
                gofTable.ttestPerformed(r) = true;
                if p > 0, gofTable.ttest_negLog10P(r) = -log10(p);
                else,     gofTable.ttest_negLog10P(r) = Inf; end
            end
        end

        % Single pass/fail decision
        gofTable.thresholdPass(r) = C.threshold;
        gofTable.hasBoundary(r)   = C.boundary;
        gofTable.bicPass(r)       = C.bic;
        gofTable.wPass(r)         = C.weight;
        gofTable.sepPass(r)       = C.separation;
        gofTable.gmmValid(r)      = C.gmmValid;
        gofTable.tailValid(r)     = C.tailValid;
        gofTable.mu2Valid(r)      = C.valid;
        gofTable.validBy(r)       = C.validBy;
        gofTable.failedCriteria(r)= C.failedText;

        if C.valid
            gofTable.muNoise(r) = M.muN; gofTable.sdNoise(r) = M.sdN; gofTable.wNoise(r) = M.wN;
        else
            gofTable.muNoise(r) = muK1;  gofTable.sdNoise(r) = sdK1;  gofTable.wNoise(r) = 1;
        end
        [fig,drew] = plotGmmDiagnostic(myData,edgesLog,name,M,C,muK1,sdK1,T,P);
    end

    gofTable.plotMu2(r) = drew;   % did the figure actually show mu2?
    saveas(fig,fullfile(figOutDir,"GMM muSort "+name+".png"));
    close(fig);

    if gofTable.mu2Valid(r)
        status = "PASS (" + gofTable.validBy(r) + ")";
    else
        status = "FAIL (" + gofTable.failedCriteria(r) + ")";
    end
    fprintf('%d/%d  %s : %s\n',i,numel(processedRows),char(name),char(status));
end

% Export (all rows, all statistics)
xlsxTable = removevars(gofTable,{'gmm','myData'});
xlsxTable.ttest_p_display = repmat("not tested",height(xlsxTable),1);
for k = 1:height(xlsxTable)
    if xlsxTable.ttestPerformed(k)
        if xlsxTable.ttest_p(k) == 0
            xlsxTable.ttest_p_display(k) = "< numerical precision";
        else
            xlsxTable.ttest_p_display(k) = string(sprintf('%.6e',xlsxTable.ttest_p(k)));
        end
    end
end
writetable(xlsxTable,fullfile(figOutDir,"byAxonGMMFits_muSort_final.xlsx"));
%% Single axon Dunnett testing and removal for Mu2
% OLD ANALYSIS DISABLED:
% The Dunnett procedure gives each individual mu2 group only one
% observation and destructively removes fitted boundaries.
%{
if ~exist("gofTable","var")
    gofTable = readtable( ...
    fullfile(figOutDir,"byAxonGMMFits_muSort.xlsx")); 
end

%ampRange=[min(cell2mat(LFPTable.LFP),[],"all"),max(cell2mat(LFPTable.LFP),[],"all")];
ampRange = globalAmpRange;
binEdges=logspace(log10(ampRange(1)),log10(ampRange(2)),101);
binCenters=convert_edges_2_centers(log10(binEdges))';
x_grid = linspace(log10(ampRange(1)),log10(ampRange(2)),100)';
gauss = @(x, m, s) (1 / sqrt(2*pi*s)) .* exp(-((x - m).^2) / (2*s));

% pvalVec

for i=1:length(all_reg)

    % Anova variables
    x=[];
    g=[];

    figure
    hold on
    regRows = find( ...
        LFPTable.Subregion == all_reg(i) & hasLFP);

    if isempty(regRows)
        warning('%s has no usable LFP data; skipping.',all_reg(i));
        continue
    end
    axonNames=string();
    noiseFitMat=[];
    goodMu2=[];
    weight2=[];
    axonID=[];
    axonNum=[];
    % [maxAmp,maxAmpIdx]=cellfun(@max,LFPTable.LFP(regRows));
    % [~,maxAmpAxonIdx]=max(maxAmp);
    % Obtain one scalar maximum per electrode.
    maxAmp = nan(numel(regRows),1);

    for k = 1:numel(regRows)
        thisLFP = LFPTable.LFP{regRows(k)};
        thisLFP = thisLFP(isfinite(thisLFP));

        if ~isempty(thisLFP)
            maxAmp(k) = max(thisLFP(:));
        end
    end

    if any(isfinite(maxAmp))
        [~,maxAmpAxonIdx] = max(maxAmp,[],'omitnan');
    else
        maxAmpAxonIdx = [];
    end
    for naxons=1:length(regRows)
        if iscell(gofTable.boundaries(regRows(naxons)))
            if ~isempty(gofTable.boundaries{regRows(naxons)})
                mu2=gofTable.mu2(regRows(naxons));
                myWeight=gofTable.weights2(regRows(naxons));
                sigma2=gofTable.sigma2(regRows(naxons));
                if mu2>gofTable.boundaries{regRows(naxons)}
                    goodMu2=[goodMu2,mu2];
                    weight2=[weight2,myWeight];
                    axonID=[axonID,gofTable.Subregion(regRows(naxons))+" FID "+gofTable.fi(regRows(naxons))+" "+gofTable.Electrode(regRows(naxons))+" #"+regRows(naxons)];
                    axonNum=[axonNum;regRows(naxons)];
                end
            end
        else
            if ~isempty(gofTable.boundaries(regRows(naxons)))
                mu2=gofTable.mu2(regRows(naxons));
                myWeight=gofTable.weights2(regRows(naxons));
                sigma2=gofTable.sigma2(regRows(naxons));
                if mu2>gofTable.boundaries(regRows(naxons))
                    goodMu2=[goodMu2,mu2];
                    weight2=[weight2,myWeight];
                end
            end
        end

        %if naxons==maxAmpAxonIdx
        if ~isempty(maxAmpAxonIdx) && naxons == maxAmpAxonIdx
            histogram(log10(LFPTable.LFP{regRows(naxons)}), log10(binEdges), 'Normalization', 'pdf', ...
        'FaceColor', [0.2 0.6 1.0], 'FaceAlpha', 0.5)
        end
    end
    if isempty(goodMu2)
        warning('%s: no valid mu2, skipping Dunnett.',all_reg(i));
        continue
    end
    % %myMu1=gofTable.mu1(regRows);
    % validMu1Rows = regRows( ...
    %     gofTable.fitStatus(regRows) == "fitted" & ...
    %     isfinite(gofTable.mu1(regRows)));
    % % myMu1 = gofTable.mu1(validMu1Rows);
    % % mu1Avg = mean(myMu1);
    % % newSD = std(gofTable.mu1(regRows));
    % % meanPrior1=max(gofTable.weights1(regRows));
    % validMu1Rows = regRows( ...
    %     gofTable.fitStatus(regRows) == "fitted" & ...
    %     isfinite(gofTable.mu1(regRows)));
    % myMu1 = gofTable.mu1(validMu1Rows);
    % newSD = std(myMu1);
    % meanPrior1 = max(gofTable.weights1(validMu1Rows),[],'omitnan');
    % plot(x_grid,gauss(x_grid,mu1Avg,newSD).*meanPrior1,"LineWidth",4,"Color","b")
    
    % Use only successfully fitted, finite mu1 values.
    validMu1Rows = regRows( ...
        gofTable.fitStatus(regRows) == "fitted" & ...
        isfinite(gofTable.mu1(regRows)));

    myMu1 = gofTable.mu1(validMu1Rows);

    if isempty(myMu1)
        warning('%s has no successfully fitted mu1 values; skipping Dunnett.', ...
            all_reg(i));
        close(gcf)
        continue
    end

    mu1Avg = mean(myMu1,'omitnan');
    newVariance = var(myMu1,'omitnan');
    meanPrior1 = max(gofTable.weights1(validMu1Rows),[],'omitnan');

    if isfinite(newVariance) && newVariance > 0 && isfinite(meanPrior1)
        plot(x_grid, ...
            gauss(x_grid,mu1Avg,newVariance).*meanPrior1, ...
            "LineWidth",4,"Color","b")
    else
        warning('%s: insufficient variation to plot the regional mu1 curve.', ...
            all_reg(i));
    end

    mu2Avg = mean(goodMu2,'omitnan');
    mu2Variance = var(goodMu2,'omitnan');
    meanPrior2 = max(weight2,[],'omitnan');

    % A single mu2 value has zero/undefined regional variance.
    if ~isfinite(mu2Variance) || mu2Variance <= 0
        mu2Variance = eps;
    end

    mu2Curve = ...
        gauss(x_grid,mu2Avg,mu2Variance).*meanPrior2;

    plot(x_grid,mu2Curve, ...
        "LineWidth",4,"Color","r")

    area(x_grid,mu2Curve, ...
        'FaceColor','r', ...
        'FaceAlpha',0.25, ...
        'EdgeColor','none')
    hold off

    ax=gca;
    xticks([-2:4])
    title(all_reg(i))
    xlabel('Log_{10} \muV');
    ylabel('Probability Density');
    axis square
    box on
    set(ax,"FontSize",32)
    ax.LineWidth=4;
    ax.TickLength=[0.05,0.025];
    xlim(log10(ampRange))

    ctrlName = all_reg(i)+" mu1";
    x=[x;myMu1;goodMu2'];
    g=[g;repmat(ctrlName,[length(myMu1),1]);axonID'+" mu2"];
    g = categorical(g);
    g = reordercats(g,[string(ctrlName); setdiff(string(categories(g)),string(ctrlName))]);
    figure
    [~,~,stats]=anovan(x,{g},"display","off");
    if numel(categories(g)) < 2
        warning('%s: need >=2 groups for Dunnett; skipping.',all_reg(i)); continue
    end
    [c,~]=multcompare(stats,"CriticalValueType","dunnett","ControlGroup",1);
    grpNames = string(stats.grpnames{1});
    for nc = 1:size(c,1)
        otherIdx = c(nc,2);
        if otherIdx == 1, otherIdx = c(nc,1); end
        idx = find(axonID(:)+" mu2" == grpNames(otherIdx), 1);
        if ~isempty(idx) && c(nc,6) > 0.05
            gofTable.boundaries{axonNum(idx)} = [];
        end
    end
end
%}
%% Per-axon bimodality summary
mu2Valid = gofTable.mu2Valid;

fprintf('\n--- mu2 validity breakdown (n = %d) ---\n',height(gofTable));
fprintf('  Fitted (K=2)         : %d\n',sum(gofTable.fitStatus=="fitted"));
fprintf('  mu2 > %.1f uV        : %d\n',P.minMu2_uV,sum(gofTable.thresholdPass));
fprintf('  Has boundary         : %d\n',sum(gofTable.hasBoundary));
fprintf('  dBIC > %g            : %d\n',P.minDeltaBIC,sum(gofTable.bicPass));
fprintf('  Weight/count pass    : %d\n',sum(gofTable.wPass));
fprintf('  Separation pass      : %d\n',sum(gofTable.sepPass));
fprintf('  ALL criteria         : %d\n',sum(mu2Valid));
fprintf('  Tail density pass    : %d\n',sum(gofTable.tailPass));
fprintf('  Valid via GMM        : %d\n',sum(gofTable.gmmValid));
fprintf('  Valid via tail only  : %d\n',sum(gofTable.tailValid & ~gofTable.gmmValid));

mismatch = gofTable.plotMu2 ~= gofTable.mu2Valid;
fprintf('  Figure/table mismatches: %d\n',sum(mismatch));
if any(mismatch)
    warning('Figures and mu2Valid disagree for %d rows.',sum(mismatch));
end

% Near misses worth looking at by eye
nearMiss = hasLFP & ~gofTable.mu2Valid & gofTable.tailFracDense >= 0.3;
disp(gofTable(nearMiss,["Subregion","fi","Electrode","tailFracDense", ...
    "mu2","nComponents","failedCriteria"]))

for i = 1:length(all_reg)
    sel = gofTable.Subregion==all_reg(i) & hasLFP;
    fprintf('  %-10s %d/%d valid\n',all_reg(i),sum(sel & mu2Valid),sum(sel));
end

% Which criterion combinations are causing failures?
failSel = hasLFP & ~mu2Valid;
[reason,~,k] = unique(gofTable.failedCriteria(failSel));
disp(table(reason,accumarray(k,1),'VariableNames',{'FailedCriteria','Count'}))
%% More Statistical tests and figure generation

if ~exist("gofTable","var")
    gofTable = readtable( ...
        fullfile(figOutDir, ...
        "byAxonGMMFits_muSort_final.xlsx"));
end

%ampRange=[min(cell2mat(LFPTable.LFP),[],"all"),max(cell2mat(LFPTable.LFP),[],"all")];
ampRange = globalAmpRange;
binEdges=logspace(log10(ampRange(1)),log10(ampRange(2)),101);
binCenters=convert_edges_2_centers(log10(binEdges))';
x_grid = linspace(log10(ampRange(1)),log10(ampRange(2)),100)';
gauss = @(x, m, s) (1 / sqrt(2*pi*s)) .* exp(-((x - m).^2) / (2*s));

%{
% ===== Rebuild per-axon validity from the Dunnett-pruned boundaries ======
% The Dunnett cell sets gofTable.boundaries{r} = [] for axons it rejects.
% An axon is therefore "valid" if it still has a boundary AND its mu2 sits
% above that boundary -- identical to the original iscell/mu2>boundaries
% logic, just collected once instead of branching inside every loop.
% Handles both the cell column (live gofTable) and the numeric column
% (gofTable restored via readtable).
mu2Valid = false(height(gofTable),1);
for r = 1:height(gofTable)
    if iscell(gofTable.boundaries)
        b = gofTable.boundaries{r};
    else
        b = gofTable.boundaries(r);
    end
    if ~isempty(b) && all(isfinite(b)) && gofTable.mu2(r) > b(1)
        mu2Valid(r) = true;
    end
end
fprintf('\nPost-Dunnett valid mu2: %d/%d axons\n', sum(mu2Valid), height(gofTable));
for i = 1:length(all_reg)
    sel = gofTable.Subregion == all_reg(i);
    fprintf('  %-10s %d/%d\n', all_reg(i), sum(sel & mu2Valid), sum(sel));
end
% ========================================================================
%}
% NEW: use the non-destructive per-electrode validity result.
mu2Valid = logical(gofTable.mu2Valid);

fprintf('\nValid mu2: %d/%d electrode pairs\n', ...
    sum(mu2Valid),height(gofTable));

for i = 1:length(all_reg)
    sel = gofTable.Subregion == all_reg(i) & hasLFP;

    fprintf('  %-10s %d/%d\n', ...
        all_reg(i), ...
        sum(sel & mu2Valid), ...
        sum(sel));
end
% Anova variables
x=[];
g=[];
xmu2=[];
gmu2=[];

for i=1:length(all_reg)
    figure
    hold on
    regRows = find(LFPTable.Subregion == all_reg(i) & hasLFP);
    if isempty(regRows)
        warning('%s has no usable LFP data; skipping.',all_reg(i));
        continue
    end
    axonNames=string();
    noiseFitMat=[];
    goodMu2=[];
    weight2=[];
    % [maxAmp,maxAmpIdx]=cellfun(@max,LFPTable.LFP(regRows));
    % [~,maxAmpAxonIdx]=max(maxAmp);
    % Obtain one scalar maximum per electrode.
    maxAmp = nan(numel(regRows),1);

    for k = 1:numel(regRows)
        thisLFP = LFPTable.LFP{regRows(k)};
        thisLFP = thisLFP(isfinite(thisLFP));

        if ~isempty(thisLFP)
            maxAmp(k) = max(thisLFP(:));
        end
    end

    if any(isfinite(maxAmp))
        [~,maxAmpAxonIdx] = max(maxAmp,[],'omitnan');
    else
        maxAmpAxonIdx = [];
    end

    % single loop -- each axon counted exactly once
    for naxons=1:length(regRows)
        r = regRows(naxons);

        if mu2Valid(r)
            goodMu2=[goodMu2,gofTable.mu2(r)];
            weight2=[weight2,gofTable.weights2(r)];
        end

        % Plot max amplitude axon
        %if naxons==maxAmpAxonIdx
        if ~isempty(maxAmpAxonIdx) && naxons == maxAmpAxonIdx
            % histogram(log10(LFPTable.LFP{r}), log10(binEdges), 'Normalization','pdf', ...
            %           'FaceColor',[0.2 0.6 1.0], 'FaceAlpha',0.5)
            % density per log10 unit, drawn on raw-uV bin edges
            pdfVals = histcounts(log10(LFPTable.LFP{r}),log10(binEdges),'Normalization','pdf');
            histogram('BinEdges',binEdges,'BinCounts',pdfVals, ...
                      'FaceColor',[0.2 0.6 1.0],'FaceAlpha',0.5)
        end
    end

    % myMu1=gofTable.mu1(regRows);
    % mu1Avg = mean(myMu1);
    % newSD = std(gofTable.mu1(regRows));
    % meanPrior1=max(gofTable.weights1(regRows));
    validMu1Rows = regRows(isfinite(gofTable.muNoise(regRows)));
    myMu1 = gofTable.muNoise(validMu1Rows);
    if isempty(myMu1)
        warning('%s has no noise estimates.',all_reg(i)); close(gcf); continue
    end
    mu1Avg      = mean(myMu1,'omitnan');
    mu1Variance = var(myMu1,'omitnan');
    meanPrior1  = max(gofTable.wNoise(validMu1Rows),[],'omitnan');
    
    if isfinite(mu1Variance) && mu1Variance > 0 && isfinite(meanPrior1)
        plot(10.^x_grid, ...
            gauss(x_grid,mu1Avg,mu1Variance).*meanPrior1, ...
            "LineWidth",4,"Color","b")
    end

    if ~isempty(goodMu2) && ~isempty(weight2)
        % mu2Avg = mean(goodMu2);
        % newSD = std(goodMu2);
        % if ~isfinite(newSD) || newSD == 0, newSD = eps; end   % single axon -> std = 0
        % meanPrior2 = max(weight2);
        % plot(x_grid,gauss(x_grid,mu2Avg,newSD).*meanPrior2,"LineWidth",4,"Color","r")
        % area(x_grid,gauss(x_grid,mu2Avg,newSD).*meanPrior2, ...
        %      'FaceColor','r','FaceAlpha',0.25,'EdgeColor','none')
        mu2Avg = mean(goodMu2,'omitnan');
        newVariance = var(goodMu2,'omitnan');
        meanPrior2 = max(weight2,[],'omitnan');

        if ~isfinite(newVariance) || newVariance <= 0
            newVariance = eps;
        end

        mu2Curve = ...
            gauss(x_grid,mu2Avg,newVariance).*meanPrior2;

        plot(10.^x_grid,mu2Curve, ...
            "LineWidth",4,"Color","r")

        area(x_grid,mu2Curve, ...
            'FaceColor','r', ...
            'FaceAlpha',0.25, ...
            'EdgeColor','none')
    else
        warning("%s: no valid mu2 to plot.", all_reg(i))
    end
    hold off

    ax=gca;
    title(all_reg(i)+"  ("+sum(mu2Valid(regRows))+"/"+numel(regRows)+" valid mu2)")
    xlabel('Amplitude (\muV)');
    applyAmpAxis(ax,FIG);
    ylabel('Probability Density');
    if exist('P','var') && isfield(P,'pdfYLim')
        applyPdfAxis(ax,P);
    else
        ylim([0 2]); yticks(0:0.2:2);   % fallback if the GMM section wasn't run
    end
    axis square
    box on
    set(ax,"FontSize",16)
    ax.LineWidth=4;
    ax.TickLength=[0.05,0.025];
    xlim(log10(ampRange))

    scaleFigureFonts(gcf,FIG.fontScale);
    saveas(gcf, fullfile(figOutDir, "RegionPDF " + all_reg(i) + ".png"))

    x=[x;myMu1];
    g=[g;repmat(all_reg(i)+" mu1",[length(myMu1),1])];
    if ~isempty(goodMu2)
        x=[x;goodMu2'];
        g=[g;repmat(all_reg(i)+" mu2",[length(goodMu2),1])];
        xmu2=[xmu2;goodMu2'];
        gmu2=[gmu2;repmat(all_reg(i)+" mu2",[length(goodMu2),1])];
    end
end

% guarded ANOVAs -- a region with no valid mu2 contributes no mu2 group
if numel(unique(g)) >= 2
    figure
    [p,tbl,stats]=anovan(x,{g});
    [c,m]=multcompare(stats);
else
    warning('Fewer than 2 groups in g; skipping ANOVA.');
    p=[]; tbl=[]; stats=[]; c=[]; m=[];
end

if numel(unique(gmu2)) >= 2
    figure
    [pmu2,tblmu2,statsmu2]=anovan(xmu2,{gmu2});
    [cmu2,mmu2]=multcompare(statsmu2);
else
    warning('Only %d region(s) with valid mu2; skipping mu2 ANOVA.',numel(unique(gmu2)));
    pmu2=[]; tblmu2=[]; statsmu2=[]; cmu2=[]; mmu2=[];
end

fprintf('\n--- groups entering the ANOVA ---\n');
disp(unique(g))
fprintf('regions with a mu2 group: %d of %d\n', numel(unique(gmu2)), numel(all_reg));
%% Make bar chart

if isempty(stats)
    error('stats is empty -- the main ANOVA was skipped. Nothing to plot.');
end

grpNames = string(stats.grpnames{1});
means = nan(length(all_reg),2);      % rows = regions, col 1 = mu1, col 2 = mu2
SEs   = nan(length(all_reg),2);
nPerGroup = zeros(length(all_reg),2);

% OLD: do not reconstruct validity from boundaries alone.
%{
if ~exist('mu2Valid','var')
    mu2Valid = false(height(gofTable),1);
    for r = 1:height(gofTable)
        if iscell(gofTable.boundaries)
            b = gofTable.boundaries{r};
        else
            b = gofTable.boundaries(r);
        end
        if ~isempty(b) && all(isfinite(b)) && gofTable.mu2(r) > b(1)
            mu2Valid(r) = true;
        end
    end
end
%}

% NEW: use the same validity definition as the preceding analysis.
if ~exist('mu2Valid','var')
    if ismember("mu2Valid", ...
            string(gofTable.Properties.VariableNames))
        mu2Valid = logical(gofTable.mu2Valid);
    else
        error(['gofTable.mu2Valid is missing. Run the per-axon ' ...
            'bimodality-criteria section before this section.']);
    end
end

for i = 1:length(all_reg)
    i1 = find(grpNames == all_reg(i)+" mu1",1);
    i2 = find(grpNames == all_reg(i)+" mu2",1);
    if ~isempty(i1), means(i,1)=m(i1,1); SEs(i,1)=m(i1,2); end
    if ~isempty(i2), means(i,2)=m(i2,1); SEs(i,2)=m(i2,2); end

    sel = gofTable.Subregion == all_reg(i);

    % OLD: this counted skipped and failed rows.
    % nPerGroup(i,1) = sum(sel);

    % NEW: count only the finite fitted mu1 values that entered the ANOVA.
    validMu1Selection = sel & isfinite(gofTable.muNoise);

    nPerGroup(i,1) = sum(validMu1Selection);
    nPerGroup(i,2) = sum(sel & mu2Valid);
end

myCats=categorical(all_reg);
myCats=reordercats(myCats,all_reg);

figure
set(gcf,'Units', 'Normalized', 'OuterPosition', [0 0 1 1])
set(gcf, 'Toolbar', 'none', 'Menu', 'none')
hBar=bar(myCats, means);
hold on

nSeries = size(means,2);             % 2 (mu1, mu2)
for s = 1:nSeries
    xe = hBar(s).XEndPoints;
    for gi = 1:numel(xe)
        if isfinite(means(gi,s))
            errorbar(xe(gi), means(gi,s), SEs(gi,s), 'k', 'linestyle','none', 'CapSize',10);
        end
    end
end

% Add sample counts above the error bars.
yl_now = ylim;
labelOffset = 0.03*range(yl_now);

for s = 1:nSeries
    xe = hBar(s).XEndPoints;

    for gi = 1:numel(xe)
        if isfinite(means(gi,s))
            text(xe(gi), ...
                means(gi,s) + SEs(gi,s) + labelOffset, ...
                string(nPerGroup(gi,s)), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom', ...
                'FontSize',12);
        else
            text(xe(gi), ...
                yl_now(1) + labelOffset, ...
                "0", ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom', ...
                'FontSize',12, ...
                'Color',[0.5 0.5 0.5]);
        end
    end
end

% Add vertical headroom so the counts are not clipped.
yl = ylim;
ylim([yl(1), yl(2) + 0.12*range(yl)])

hold off

%Change b/w low and high gamma
title("Low Gamma Source Amplitudes Above Noise")
%title("High Gamma Source Amplitudes Above Noise")
subtitle("Numbers above bars indicate n (fitted electrode–axon pairs)")
xlabel("Subregion")
ylabel("Average log_{10} \muV")
legend({'\mu_1 (noise)','\mu_2 (signal)'},'Location','eastoutside')

ax=gca;
ax.FontSize=16;
axis square
box on
ax.LineWidth=4;
ax.TickLength=[0.05,0.025];

scaleFigureFonts(gcf,FIG.fontScale);
saveas(gcf, fullfile(figOutDir, "Mu1Mu2_BarChart.png"))

%% Subregion ANOVA + repeated-measures (array-adjusted) tests
% Assumes each fi = one array/culture recording (the repeated-measures subject).
% If several fi come from the same culture, replace gofTable.fi with a culture ID.
measures = ["mu2","muNoise"];
statsXlsx = fullfile(figOutDir,"SubregionStats.xlsx");
if isfile(statsXlsx), delete(statsXlsx); end

for mName = measures
    if mName == "mu2"
        useRow = hasLFP & mu2Valid & isfinite(gofTable.mu2);
        label  = "mu2 (signal)";
    else
        useRow = hasLFP & isfinite(gofTable.muNoise);
        label  = "mu1 (noise)";
    end

    S = table(gofTable.(mName)(useRow), ...
        categorical(gofTable.Subregion(useRow),all_reg), ...
        categorical(gofTable.fi(useRow)), ...
        'VariableNames',{'y','Subregion','Array'});
    S.Subregion = removecats(S.Subregion);
    regs   = categories(S.Subregion);
    arrays = categories(S.Array);

    fprintf('\n================ %s : %d electrode pairs, %d arrays, %d subregions ================\n', ...
        label,height(S),numel(arrays),numel(regs));
    if numel(regs) < 2
        warning('%s: fewer than 2 subregions with data; skipping.',label); continue
    end

    % ---------- (1) One-way ANOVA, Tukey-Kramer post hoc ----------
    [pA,tblA,stA] = anova1(S.y,S.Subregion,'off');
    eta2 = tblA{2,2}/tblA{4,2};
    fprintf('[1] One-way ANOVA: F(%d,%d) = %.3f, p = %.4g, eta^2 = %.3f\n', ...
        tblA{2,3},tblA{3,3},tblA{2,5},pA,eta2);
    cA = multcompare(stA,'CriticalValueType','tukey-kramer','Display','off');
    gn = string(stA.gnames);
    tukeyTbl = table(gn(cA(:,1)),gn(cA(:,2)),cA(:,4),cA(:,3),cA(:,5),cA(:,6), ...
        'VariableNames',{'GroupA','GroupB','Diff_log10','CI_low','CI_high','p_TukeyKramer'});
    disp(tukeyTbl)
    writetable(tukeyTbl,statsXlsx,'Sheet',char(mName+"_ANOVA_Tukey"));

    % ---------- (2) Repeated-measures ANOVA (arrays = subjects) ----------
    W = nan(numel(arrays),numel(regs));
    for a = 1:numel(arrays)
        for s = 1:numel(regs)
            sel = S.Array==arrays{a} & S.Subregion==regs{s};
            if any(sel), W(a,s) = mean(S.y(sel)); end   % average electrodes within array
        end
    end
    complete = all(isfinite(W),2);
    fprintf('[2] Repeated-measures ANOVA: %d/%d arrays have all %d subregions\n', ...
        sum(complete),numel(arrays),numel(regs));
    if sum(complete) >= max(3,numel(regs))
        try
            vn     = matlab.lang.makeValidName(regs(:)');      % "EC-DG" -> "EC_DG"
            wideT  = array2table(W(complete,:),'VariableNames',vn);
            within = table(categorical(regs(:),regs),'VariableNames',{'Subregion'});
            rm = fitrm(wideT,sprintf('%s-%s ~ 1',vn{1},vn{end}),'WithinDesign',within);
            ranTbl = ranova(rm,'WithinModel','Subregion');
            disp(ranTbl)
            disp(mauchly(rm))
            fprintf('    Uncorrected p = %.4g | Greenhouse-Geisser p = %.4g | Huynh-Feldt p = %.4g\n', ...
                ranTbl.pValue(1),ranTbl.pValueGG(1),ranTbl.pValueHF(1));
            rmPost = multcompare(rm,'Subregion','ComparisonType','bonferroni');
            disp(rmPost)
            writetable(ranTbl,statsXlsx,'Sheet',char(mName+"_RMANOVA"),'WriteRowNames',true);
            writetable(rmPost,statsXlsx,'Sheet',char(mName+"_RM_Bonferroni"));
        catch ME
            warning('%s: repeated-measures ANOVA failed (%s).',label,ME.message);
        end
    else
        warning('%s: too few complete arrays for repeated-measures ANOVA; see mixed model.',label);
    end

    % ---------- (3) Linear mixed model: y ~ Subregion + (1|Array) ----------
    if numel(arrays) >= 2
        lme  = fitlme(S,'y ~ Subregion + (1|Array)');
        aLme = anova(lme,'DFMethod','satterthwaite');
        fprintf('[3] Mixed model (random intercept per array):\n'); disp(aLme)

        cn    = string(lme.CoefficientNames);
        beta  = lme.Coefficients.Estimate;
        pairs = nchoosek(1:numel(regs),2);
        est = nan(size(pairs,1),1); pv = est;
        for q = 1:size(pairs,1)
            H  = zeros(1,numel(cn));
            ia = find(cn == "Subregion_"+regs{pairs(q,1)});   % reference level -> empty
            ib = find(cn == "Subregion_"+regs{pairs(q,2)});
            H(ia) = 1; H(ib) = -1;
            est(q) = H*beta;
            pv(q)  = coefTest(lme,H,0,'DFMethod','satterthwaite');
        end
        lmeTbl = table(string(regs(pairs(:,1))),string(regs(pairs(:,2))),est,pv,holmAdjust(pv), ...
            'VariableNames',{'GroupA','GroupB','Diff_log10','p_raw','p_Holm'});
        disp(lmeTbl)
        writetable(lmeTbl,statsXlsx,'Sheet',char(mName+"_LME_Holm"));
    end
end
fprintf('\nStatistics written to %s\n',statsXlsx); 

%% ===================== Local functions =====================
function T = tailDensityCheck(x,edgesLog,P)
nAbove = sum(x > P.minMu2_log);
T = struct('pass',false,'fracDense',0,'tailEnd',NaN, ...
    'nAbove',nAbove,'nTailBins',0,'mass',nAbove/numel(x));
pdfVals = histcounts(x,edgesLog,'Normalization','pdf');
ctr = (edgesLog(1:end-1)+edgesLog(2:end))/2;
inTail = ctr > P.minMu2_log;
occupied = inTail & pdfVals >= P.tailEndDensity;
if ~any(occupied), return; end
T.tailEnd = max(ctr(occupied));
region = inTail & ctr <= T.tailEnd;
T.nTailBins = sum(region);
T.fracDense = sum(region & pdfVals >= P.tailMinDensity)/T.nTailBins;
denseEnough = T.fracDense >= P.tailMinFraction || ...
    (T.fracDense >= P.tailMinFractionLow && T.mass >= P.tailMinMass);
T.pass = T.nTailBins >= P.minTailBins && denseEnough && T.nAbove >= P.minCount2;
end

function [best,Cbest] = selectSignalModel(x,bic1,T,P,options,regValue)
best = []; Cbest = [];
models = fitCandidates(x,P,options,regValue,T);
if P.allowEmpiricalTail && T.pass
    Me = empiricalTailModel(x,P);
    if ~isempty(Me), models{end+1} = Me; end
end
if isempty(models), return; end

N = numel(x); nM = numel(models);
Cs = cell(nM,1); valid = false(nM,1); isEmp = false(nM,1);
K = zeros(nM,1); bic = inf(nM,1);
for k = 1:nM
    Cs{k}    = evaluateMu2Criteria(models{k},bic1,T,N,P);
    valid(k) = Cs{k}.valid;
    isEmp(k) = models{k}.src == "empirical_tail";
    K(k)     = models{k}.K;
    if isfinite(models{k}.bic), bic(k) = models{k}.bic; end
end
% 1) valid fitted model (lowest BIC)  2) empirical fallback  3) best K=2 for reporting
pick = find(valid & ~isEmp);
if isempty(pick), pick = find(valid); end
if isempty(pick), pick = find(K == 2 & ~isEmp); end
if isempty(pick), pick = 1:nM; end
[~,j] = min(bic(pick));
best = models{pick(j)}; Cbest = Cs{pick(j)};
end

function models = fitCandidates(x,P,options,regValue,T)
models = {};
lowD  = x(x <= P.minMu2_log);
highD = x(x >  P.minMu2_log);
hasTail = numel(highD) >= P.minCount2 && numel(lowD) >= P.minCount2;
for K = 2:P.maxK
    if K >= 3 && P.requireTailForK3 && ~T.pass
        continue; 
    end
    try
        g = fitgmdist(x,K,'Replicates',P.nReplicates,'Options',options, ...
            'RegularizationValue',regValue);
        models{end+1} = summarizeModel(g,"K"+K+" kmeans++",x);
    catch
    end
    if hasTail && K <= 3
        try
            s = targetedStart(lowD,highD,numel(x),K,P);
            g = fitgmdist(x,K,'Start',s,'Options',options, ...
                'RegularizationValue',regValue);
            models{end+1} = summarizeModel(g,"K"+K+" targeted",x);
        catch
        end
    end
end
end

function s = targetedStart(lowD,highD,N,K,P)
w2 = min(max(numel(highD)/N,0.01),0.40);
vN = P.seedSD1^2;                 % seeded noise variance (SD = 0.3 log10 units)
vH = max(var(highD,1),1e-4);      % signal variance from data above the floor
if K == 2
    mu = [P.seedMu1; median(highD)];
    v  = [vN; vH];
    w  = [1-w2, w2];
else   % K = 3: noise core + noise right-skew + signal on the tail
    mu = [P.seedMu1; (P.seedMu1+P.minMu2_log)/2; median(highD)];
    v  = [vN; vN; vH];
    w  = [0.6*(1-w2), 0.4*(1-w2), w2];
end
s.mu = mu; s.Sigma = reshape(v,1,1,K); s.ComponentProportion = w;
end

function M = summarizeModel(g,src,x)
[mu,idx] = sort(g.mu(:),'ascend');
v = squeeze(g.Sigma); v = v(:); v = v(idx);
w = g.ComponentProportion(:); w = w(idx);
M = packModel(mu,v,w,numel(mu),src,g.BIC,g.NegativeLogLikelihood,x);
M.gmm = g;
end

function M = empiricalTailModel(x,P)
M = [];
lowD  = x(x <= P.minMu2_log);
highD = x(x >  P.minMu2_log);
if numel(highD) < P.minCount2 || numel(lowD) < P.minCount2, return; end
w2 = numel(highD)/numel(x);
M = packModel([mean(lowD); mean(highD)], [var(lowD,1); var(highD,1)], ...
    [1-w2; w2], 2, "empirical_tail", NaN, NaN, x);
end

function M = packModel(mu,v,w,sigIdx,src,bic,nll,x)
M.mu = mu; M.vr = v; M.w = w; M.K = numel(mu);
M.src = string(src); M.bic = bic; M.nll = nll; M.gmm = [];
M.sigIdx = sigIdx;
M.noiseIdx = setdiff(1:numel(mu),sigIdx);
n = M.noiseIdx;
M.wN  = sum(w(n));
M.muN = sum(w(n).*mu(n))/M.wN;
M.sdN = sqrt(max(sum(w(n).*(v(n)+mu(n).^2))/M.wN - M.muN^2, eps));
M.mu2 = mu(sigIdx); M.sd2 = sqrt(v(sigIdx)); M.w2 = w(sigIdx);
M.bnd = findNoiseSignalBoundary(M,min(x),max(x));
end

function d = noiseDensity(M,xg)
d = zeros(size(xg));
for j = M.noiseIdx(:)'
    d = d + M.w(j)*normpdf(xg,M.mu(j),sqrt(M.vr(j)));
end
end

function bnd = findNoiseSignalBoundary(M,xMin,xMax)
bnd = NaN;
if ~(isfinite(M.muN) && isfinite(M.mu2)) || M.mu2 <= M.muN, return; end
% Signal must dominate at its own mean, otherwise there is no real boundary
if noiseDensity(M,M.mu2) >= M.w2*normpdf(M.mu2,M.mu2,M.sd2), return; end
xg = linspace(min(xMin,M.muN),max(xMax,M.mu2),20000)';
d = noiseDensity(M,xg) - M.w2*normpdf(xg,M.mu2,M.sd2);
k = find(d(1:end-1).*d(2:end) <= 0);
if isempty(k), return; end
xc = xg(k) - d(k).*(xg(k+1)-xg(k))./(d(k+1)-d(k));
bad = ~isfinite(xc); xc(bad) = xg(k(bad));
xc = xc(xc > M.muN & xc < M.mu2);
if ~isempty(xc), bnd = max(xc); end   % where signal takes over below mu2
end

function C = evaluateMu2Criteria(M,bic1,T,N,P)
C.threshold  = isfinite(M.mu2) && M.mu2 > P.minMu2_log;
C.boundary   = isfinite(M.bnd);
C.bic        = isfinite(bic1) && isfinite(M.bic) && (bic1-M.bic) > P.minDeltaBIC;
C.weight     = isfinite(M.w2) && M.w2 >= P.minWeight2 && M.w2*N >= P.minCount2;
C.separation = isfinite(M.sdN) && M.sdN > 0 && M.mu2 > M.muN + P.minSeparation*M.sdN;
C.tail       = T.pass;

k3OK = M.K < 3 || ~P.requireTailForK3 || C.tail;
gmmTailOK = T.fracDense >= P.gmmMinTailFrac;
C.gmmValid = M.src ~= "empirical_tail" && C.threshold && ...
    (C.boundary || ~P.requireBoundary) && C.bic && C.weight && ...
    C.separation && k3OK && gmmTailOK;
C.tailValid = C.tail && C.threshold && C.weight && ...
    (C.separation || ~P.tailRequireSeparation);
C.valid = C.gmmValid || C.tailValid;

if C.gmmValid && C.tailValid, C.validBy = "GMM + tail density";
elseif C.gmmValid,            C.validBy = "GMM criteria";
elseif C.tailValid,           C.validBy = "tail density";
else,                         C.validBy = "none";
end

f = strings(0,1);
if ~C.valid
    if ~C.threshold, f(end+1) = "mu2 below " + P.minMu2_uV + " uV"; end
    if ~C.boundary && P.requireBoundary, f(end+1) = "no boundary"; end
    if ~C.bic,        f(end+1) = "BIC"; end
    if ~C.weight,     f(end+1) = "weight/count"; end
    if ~C.separation, f(end+1) = "separation"; end
    if ~C.tail,       f(end+1) = "tail density"; end
    if ~k3OK,         f(end+1) = "K=3 without tail"; end
    if ~gmmTailOK, f(end+1) = "weak tail (GMM)"; end
end
if isempty(f), C.failedText = "none"; else, C.failedText = strjoin(f,", "); end
end

function [fig,drewMu2] = plotGmmDiagnostic(x,edgesLog,name,M,C,muK1,sdK1,T,P)
fig = figure('Visible','off','Color','w','Position',[100 100 1300 950]); hold on
ax = gca;

% Density per log10 unit (same values as before), drawn on raw-uV edges
pdfVals = histcounts(x,edgesLog,'Normalization','pdf');
histogram(ax,'BinEdges',10.^edgesLog,'BinCounts',pdfVals, ...
    'FaceColor',[0.55 0.78 1.00],'EdgeColor',[0.10 0.25 0.40], ...
    'FaceAlpha',0.65,'DisplayName','Observed data');

pad = max(0.1*range(x),0.1);
xg  = linspace(min(x)-pad,max(x)+pad,2000)';   % model evaluated in log10 units
uv  = 10.^xg;                                   % ...and plotted in uV
drewMu2 = ~isempty(C) && C.valid;

xline(P.minMu2_uV,'k:','LineWidth',1.5, ...
    'DisplayName',sprintf('\\mu_2 floor (%.1f \\muV)',P.minMu2_uV));
yline(P.tailMinDensity,':','Color',[0.4 0.4 0.4], ...
    'DisplayName',sprintf('Tail density %.2f',P.tailMinDensity));

if drewMu2
    dN = noiseDensity(M,xg);
    dS = M.w2*normpdf(xg,M.mu2,M.sd2);
    plot(uv,dN,'b-','LineWidth',3,'DisplayName', ...
        sprintf('Noise: \\mu_1 = %.2f \\muV (%d comp.)',10^M.muN,numel(M.noiseIdx)));
    plot(uv,dS,'r-','LineWidth',3,'DisplayName', ...
        sprintf('Signal: \\mu_2 = %.1f \\muV',10^M.mu2));
    plot(uv,dN+dS,'k--','LineWidth',2,'DisplayName','Total model');
    xline(10^M.muN,'b:','LineWidth',2,'HandleVisibility','off');
    xline(10^M.mu2,'r:','LineWidth',2,'HandleVisibility','off');
    if isfinite(M.bnd)
        xline(10^M.bnd,'m-','LineWidth',3, ...
            'DisplayName',sprintf('Boundary = %.1f \\muV',10^M.bnd));
    end
    ttl = sprintf('PASS (%s; %s) | \\mu_1=%.2f \\muV, \\mu_2=%.1f \\muV, w_2=%.3f', ...
        char(C.validBy),char(M.src),10^M.muN,10^M.mu2,M.w2);
else
    plot(uv,normpdf(xg,muK1,sdK1),'b-','LineWidth',3, ...
        'DisplayName',sprintf('\\mu_1 (single Gaussian) = %.2f \\muV',10^muK1));
    xline(10^muK1,'b:','LineWidth',2,'HandleVisibility','off');
    if isempty(C), ft = "all fits failed"; else, ft = C.failedText; end
    ttl = sprintf('FAIL | \\mu_1=%.2f \\muV, SD_1=%.3f log_{10} | failed: %s', ...
        10^muK1,sdK1,char(ft));
end
tailTxt = sprintf('Tail: %.0f%% of bins above floor have pdf \\geq %.2f', ...
    100*T.fracDense,P.tailMinDensity);

title({char(name),ttl,tailTxt},'FontSize',9);
applyAmpAxis(ax,P.FIG);
applyPdfAxis(ax,P);
xlabel('Amplitude (\muV)'); ylabel('Probability Density (per log_{10} \muV)');
legend('show','Location','best'); box on; hold off
scaleFigureFonts(fig,P.FIG.fontScale);
end

function applyPdfAxis(ax,P)
ylim(ax,P.pdfYLim);
yticks(ax,P.pdfYTicks);
ax.YLimMode  = 'manual';
ax.YTickMode = 'manual';
end

function applyAmpAxis(ax,FIG)
ax.XScale = 'log';
xlim(ax,FIG.ampXLim);
xticks(ax,FIG.ampXTicks);
xticklabels(ax,FIG.ampXTickLabels);
ax.XLimMode  = 'manual';
ax.XTickMode = 'manual';
end

function scaleFigureFonts(fig,factor)
if nargin < 2, factor = 2; end
if isappdata(fig,'fontsScaled'), return; end        % never scale twice
objs = [findall(fig,'Type','axes'); findall(fig,'Type','legend'); ...
        findall(fig,'Type','colorbar'); findall(fig,'Type','text'); ...
        findall(fig,'Type','constantline')];
if isempty(objs), return; end
orig = get(objs,'FontSize');                        % record originals first
if ~iscell(orig), orig = {orig}; end
for k = 1:numel(objs)
    set(objs(k),'FontSize',factor*orig{k});
end
setappdata(fig,'fontsScaled',true);
end

function pAdj = holmAdjust(p)
p = p(:); m = numel(p);
[ps,ord] = sort(p);
adj = min(1, cummax((m-(1:m)'+1).*ps));
pAdj = nan(m,1); pAdj(ord) = adj;
end