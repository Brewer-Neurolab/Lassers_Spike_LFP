%% Setup
clear
clc
close all

saveDir="C:\BrewerLabResearch\GitHub\Lassers_Spike_LFP\Gamma Scripts";

parent_axons_dir="C:\BrewerLabResearch\OneDrive_1_7-16-2025\downsampled tunnels\ASR\High_Gamma"; %Change b/w low and high gamma
axons_dir=dir(parent_axons_dir);
axons_folders=string({axons_dir.name});
axons_folders=axons_folders([axons_dir.isdir]);
axons_folders=axons_folders(3:end);

figOutDir = "C:\BrewerLabResearch\Presentations&Figures\GaussFitFigsASR_HighGamma"; %Change b/w low and high gamma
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
all_reg=interRegions;
%all_reg=["EC-DG"];
% ===== Global figure settings (used by every plot) =====
FIG = struct();
FIG.ampXLim        = [0.1 1000];                    % uV
FIG.ampXTicks      = [0.1 1 10 100 1000];
FIG.ampXTickLabels = ["0.1","1","10","100","1000"];
FIG.fontScale      = 2;                             % 2 = double all font sizes
% Explicit sizes (points) for the GMM muSort and Mu1Mu2 bar-chart figures.
% Canvas size is fixed so these sizes look the same in every PNG.
FIG.gmm = struct('plotPx',[1100 850],'tick',40,'label',44,'title',36, ...
                 'legend',24,'axLine',3,'plotLine',4);
FIG.bar = struct('figPx',[2000 1100],'tick',40,'label',44,'title',44, ...
                 'subtitle',32,'legend',28,'nLabel',32,'axLine',4);

% RegionPDF and Gauss figures (these use axis square, so keep plotPx square)
FIG.plotPx     = [850 850];   % plot box only, in pixels
FIG.legendSize = 22;          % final legend size in points

% Draw every saved figure at 60% size so it fits on the laptop screen,
% then export at a higher DPI so each PNG keeps its full size.
FIG.renderScale    = 0.6;    % lower to 0.55 if you still get the screen warning
FIG.exportDPI      = round(get(groot,'ScreenPixelsPerInch')/FIG.renderScale);
FIG.gmm            = scaleSizes(FIG.gmm,FIG.renderScale);
FIG.bar            = scaleSizes(FIG.bar,FIG.renderScale);
FIG.plotPx         = round(FIG.plotPx*FIG.renderScale);
FIG.legendSize     = FIG.legendSize*FIG.renderScale;
FIG.fontScaleSaved = FIG.fontScale*FIG.renderScale;   % for saved figures only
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
    nsamples_combine_thresh=(1/300)*re_fs*3; %Change b/w low and high gamma
    % nsamples_combine_thresh=[];

    %define min lfp length as 2x shortest gamma cycle
    minLFPCycles=2; %default 2
    minLFPLength=(1/300)*minLFPCycles*re_fs; %Change b/w low and high gamma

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
P.seedMu1         = 0.1;%0.3; %Change b/w low and high gamma
P.seedSD1         = 0.35;%0.3; %Change b/w low and high gamma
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
    saveFig(fig,fullfile(figOutDir,"GMM muSort "+name+".png"),FIG);           % GMM loop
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
% Anova variables
x=[]; g=[]; xmu2=[]; gmu2=[];

% How the regional mu1/mu2 curves are built:
%   "between" = original: mean of electrode mus, SD ACROSS electrodes, max weight
%   "pooled"  = mean of electrode mus, SD = sqrt(mean within-electrode var + between var), mean weight
P.regionCurveMode = "between";
xgLog = linspace(log10(FIG.ampXLim(1))-0.5, log10(FIG.ampXLim(2))+0.5, 2000)';
RG = struct('region',{},'G1',{},'G2',{},'rows1',{},'rows2',{});   % reused by the Gaussian-figure section

for i = 1:length(all_reg)
    regRows = find(LFPTable.Subregion == all_reg(i) & hasLFP);
    if isempty(regRows)
        warning('%s has no usable LFP data; skipping.',all_reg(i)); continue
    end

    rows1 = regRows(isfinite(gofTable.muNoise(regRows)));
    rows2 = regRows(mu2Valid(regRows) & isfinite(gofTable.mu2(regRows)));
    G1 = regionGaussian(gofTable.muNoise(rows1),gofTable.sdNoise(rows1),gofTable.wNoise(rows1),P.regionCurveMode);
    G2 = regionGaussian(gofTable.mu2(rows2),gofTable.std2(rows2),gofTable.weights2(rows2),P.regionCurveMode);
    RG(i).region = all_reg(i); RG(i).G1 = G1; RG(i).G2 = G2;
    RG(i).rows1  = rows1;      RG(i).rows2 = rows2;
    if G1.n == 0
        warning('%s has no noise estimates; skipping.',all_reg(i)); continue
    end

    % Electrode with the largest amplitude (histogram drawn behind the curves)
    maxAmp = cellfun(@(v) max([v(isfinite(v)); -Inf]), LFPTable.LFP(regRows));
    [~,kMax] = max(maxAmp);
    pdfVals = histcounts(log10(LFPTable.LFP{regRows(kMax)}),log10(binEdges),'Normalization','pdf');

    fig = figure('Color','w','Position',[100 100 1000 900], 'Visible','off');
    ax = axes(fig); hold(ax,'on')
    histogram(ax,'BinEdges',binEdges,'BinCounts',pdfVals, ...
        'FaceColor',[0.2 0.6 1.0],'FaceAlpha',0.5, ...
        'DisplayName',"Max-amplitude electrode (FID "+LFPTable.fi(regRows(kMax))+")");
    plot(ax,10.^xgLog,G1.w*gpdf(xgLog,G1.mu,G1.sd),'b','LineWidth',4, ...
        'DisplayName',sprintf('\\mu_1 = %.2f \\muV (n=%d)',10^G1.mu,G1.n));
    if G2.n > 0
        y2 = G2.w*gpdf(xgLog,G2.mu,G2.sd);
        plot(ax,10.^xgLog,y2,'r','LineWidth',4, ...
            'DisplayName',sprintf('\\mu_2 = %.1f \\muV (n=%d)',10^G2.mu,G2.n));
        area(ax,10.^xgLog,y2,'FaceColor','r','FaceAlpha',0.25, ...
            'EdgeColor','none','HandleVisibility','off');
    else
        warning("%s: no valid mu2 to plot.",all_reg(i))
    end
    hold(ax,'off')

    title(ax,all_reg(i)+"  ("+G2.n+"/"+numel(regRows)+" valid \mu_2)")
    xlabel(ax,'Amplitude (\muV)'); ylabel(ax,'Probability Density (per log_{10} \muV)');
    axis(ax,'square'); box(ax,'on')
    set(ax,'FontSize',16); ax.LineWidth = 4; ax.TickLength = [0.05,0.025];
    legend(ax,'Location','northeast')
    if isfield(P,'pdfYLim'), applyPdfAxis(ax,P); else, ylim(ax,[0 2]); yticks(ax,0:0.2:2); end
    applyAmpAxis(ax,FIG);                  % must be the LAST x-axis command
    scaleFigureFonts(fig,FIG.fontScaleSaved);
    layoutPlotLegend(ax,FIG.plotPx,FIG.legendSize);
    saveFig(fig,fullfile(figOutDir,"RegionPDF "+all_reg(i)+".png"),FIG);      % RegionPDF
    close(fig)

    % ANOVA inputs (same as before)
    x = [x; gofTable.muNoise(rows1)];
    g = [g; repmat(all_reg(i)+" mu1",numel(rows1),1)];
    if ~isempty(rows2)
        x    = [x;    gofTable.mu2(rows2)];
        g    = [g;    repmat(all_reg(i)+" mu2",numel(rows2),1)];
        xmu2 = [xmu2; gofTable.mu2(rows2)];
        gmu2 = [gmu2; repmat(all_reg(i)+" mu2",numel(rows2),1)];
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
%% Reference-style subregion figures and grouped bar chart
% Run this after the preceding RegionPDF section, which builds RG.
%
% Each region figure contains:
%   - Average per-pair amplitude histogram
%   - Pale individual electrode-axon-pair curves
%   - Bold regional mu1 and mu2 curves
%
% Sample sizes are printed to the Command Window rather than
% being placed on the figures.

if ~exist('RG','var')
    error('Run the preceding RegionPDF section first to build RG.');
end

% Evaluate the PDFs in log10 amplitude, but plot against raw uV.
% applyAmpAxis will display these raw values with logarithmic spacing.
plotX_log = linspace(log10(FIG.ampXLim(1)), ...
                     log10(FIG.ampXLim(2)), 2000)';
plotAmplitude = 10.^plotX_log;

% binEdges is the global amplitude range established earlier.
histEdgesLog = log10(binEdges);

% Colors
blue = [0.05 0.30 0.95];
red  = [0.90 0.08 0.08];

% Pale colors make the individual curves look translucent.
% Using pale RGB colors also works reliably in PNG exports.
paleBlue = 0.72*[1 1 1] + 0.28*blue;
paleRed  = 0.72*[1 1 1] + 0.28*red;

nRegions = numel(all_reg);

% Values for the grouped bar chart:
% column 1 = mu1; column 2 = mu2.
barMeans = nan(nRegions,2);
barSE    = nan(nRegions,2);
barN     = zeros(nRegions,2);

fprintf('\n--- Sample sizes for subregion figures ---\n');
fprintf('Counts refer to electrode-axon pairs.\n\n');

for i = 1:nRegions

    % All pairs in this subregion with usable amplitude data.
    regRows = find( ...
        LFPTable.Subregion == all_reg(i) & hasLFP);

    if isempty(regRows) || i > numel(RG) || isempty(RG(i).region)
        fprintf('%s: no usable LFP data\n',char(all_reg(i)));
        continue
    end

    rows1 = RG(i).rows1;
    rows2 = RG(i).rows2;

    G1 = RG(i).G1;
    G2 = RG(i).G2;

    if G1.n == 0
        fprintf('%s: no usable mu1 estimates\n',char(all_reg(i)));
        continue
    end

    % Make one PDF per pair, then average the PDFs. This gives
    % each pair equal weight in the background histogram.
    pairPdf = nan(numel(regRows),numel(histEdgesLog)-1);

    for j = 1:numel(regRows)
        amplitudes = LFPTable.LFP{regRows(j)}(:);
        amplitudes = amplitudes( ...
            isfinite(amplitudes) & amplitudes > 0);

        x = log10(amplitudes);

        pairPdf(j,:) = histcounts( ...
            x, histEdgesLog, 'Normalization','pdf');
    end

    meanPdf = mean(pairPdf,1,'omitnan');

    fig = figure( ...
        'Color','w', ...
        'Visible','off', ...
        'Units','pixels', ...
        'Position',[100 100 650 570]);

    ax = axes(fig);
    hold(ax,'on');

    % Background histogram
    % Bin heights remain densities per log10(uV), calculated above.
    % Bin positions are raw amplitude in uV.
    histogram(ax, ...
        'BinEdges',10.^histEdgesLog, ...
        'BinCounts',meanPdf, ...
        'FaceColor',[0.25 0.55 0.85], ...
        'FaceAlpha',0.38, ...
        'EdgeColor','none', ...
        'HandleVisibility','off');

    % Pale individual mu1 curves
    for j = 1:numel(rows1)
        r = rows1(j);

        if ~isfinite(gofTable.sdNoise(r)) || ...
                gofTable.sdNoise(r) <= 0 || ...
                ~isfinite(gofTable.wNoise(r))
            continue
        end

        y = gofTable.wNoise(r) .* gpdf( ...
            plotX_log, ...
            gofTable.muNoise(r), ...
            gofTable.sdNoise(r));

        plot(ax,plotAmplitude,y, ...
            'Color',paleBlue, ...
            'LineWidth',1.1, ...
            'HandleVisibility','off');
    end

    % Pale individual mu2 curves
    for j = 1:numel(rows2)
        r = rows2(j);

        if ~isfinite(gofTable.std2(r)) || ...
                gofTable.std2(r) <= 0 || ...
                ~isfinite(gofTable.weights2(r))
            continue
        end

        y = gofTable.weights2(r) .* gpdf( ...
            plotX_log, ...
            gofTable.mu2(r), ...
            gofTable.std2(r));

        plot(ax,plotAmplitude,y, ...
            'Color',paleRed, ...
            'LineWidth',1.1, ...
            'HandleVisibility','off');
    end

    % Bold regional mu1 curve
    y1 = G1.w .* gpdf(plotX_log,G1.mu,max(G1.sd,1e-6));

    plot(ax,plotAmplitude,y1, ...
        'Color',blue, ...
        'LineWidth',2.7, ...
        'DisplayName','\mu_1');

    % Bold regional mu2 curve and pale red fill
    if G2.n > 0
        y2 = G2.w .* gpdf(plotX_log,G2.mu,max(G2.sd,1e-6));

        area(ax,plotAmplitude,y2, ...
            'FaceColor',red, ...
            'FaceAlpha',0.12, ...
            'EdgeColor','none', ...
            'HandleVisibility','off');

        plot(ax,plotAmplitude,y2, ...
            'Color',red, ...
            'LineWidth',2.7, ...
            'DisplayName','\mu_2');
    end

    hold(ax,'off');

    % A), B), C), etc., to match the reference.
    panelLetter = char(64+i);
    title(ax,sprintf('%c) %s',panelLetter,char(all_reg(i))));

    xlabel(ax,'Amplitude (\muV)');
    ylabel(ax,'Probability density (per log_{10} \muV)');

    % Already defined in your script:
    % x-axis is logarithmic, with ticks at 0.1, 1, 10, 100, 1000 uV.
    applyAmpAxis(ax,FIG);

    % Fixed density axis.
    ax.YScale = 'linear';
    ylim(ax,[0 2]);
    yticks(ax,0:0.2:2);
    ax.YLimMode = 'manual';
    ax.YTickMode = 'manual';

    axis(ax,'square');
    box(ax,'on');

    ax.LineWidth = 1.3;
    ax.FontSize = 15;

    legend(ax,'Location','northeast','Box','off');

    % Save each subregion as a separate PNG.
    saveFig(fig,fullfile(figOutDir, ...
        "RegionComponents "+all_reg(i)+".png"),FIG);

    close(fig);

    % Collect the same pair-level estimates for the bar chart.
    values1 = gofTable.muNoise(rows1);
    values2 = gofTable.mu2(rows2);

    barN(i,1) = numel(values1);
    barN(i,2) = numel(values2);

    if ~isempty(values1)
        barMeans(i,1) = mean(values1);
        barSE(i,1) = std(values1)/sqrt(numel(values1));
    end

    if ~isempty(values2)
        barMeans(i,2) = mean(values2);
        barSE(i,2) = std(values2)/sqrt(numel(values2));
    end

    % For example: mu2: n = 5 of 11.
    fprintf('%-8s  mu1: n = %d of %d; mu2: n = %d of %d\n', ...
        char(all_reg(i)), ...
        numel(rows1),numel(regRows), ...
        numel(rows2),numel(regRows));

end

%% Reference-style grouped bar chart
% Preserve the existing statistics calculated in log10 amplitude.
% Back-transform them to raw uV for display on a logarithmic y-axis.

barMeans_uV = 10.^barMeans;

% Back-transformed mean +/- SE endpoints.
% These become asymmetric error bars in raw amplitude coordinates.
barLower_uV = 10.^(barMeans - barSE);
barUpper_uV = 10.^(barMeans + barSE);

barErrLower_uV = barMeans_uV - barLower_uV;
barErrUpper_uV = barUpper_uV - barMeans_uV;

fig = figure( ...
    'Color','w', ...
    'Visible','off', ...
    'Units','pixels', ...
    'Position',[100 100 800 800]);

ax = axes(fig);

regCats = reordercats(categorical(all_reg),all_reg);

% A log axis cannot include a zero baseline.
% Use the requested lower amplitude limit as the bar baseline.
bars = bar(ax,regCats,barMeans_uV, ...
    'grouped', ...
    'BaseValue',FIG.ampXLim(1));

bars(1).FaceColor = blue;
bars(2).FaceColor = red;

% Amplitude is on the Y-axis for this chart.
ax.YScale = 'log';

hold(ax,'on');

for component = 1:2

    ok = isfinite(barMeans_uV(:,component)) & ...
         isfinite(barErrLower_uV(:,component)) & ...
         isfinite(barErrUpper_uV(:,component)) & ...
         barMeans_uV(:,component) > 0;

    xEnd = bars(component).XEndPoints;
    xEnd = xEnd(:);

    errorbar(ax, ...
        xEnd(ok), ...
        barMeans_uV(ok,component), ...
        barErrLower_uV(ok,component), ...
        barErrUpper_uV(ok,component), ...
        'k', ...
        'LineStyle','none', ...
        'LineWidth',1.5, ...
        'CapSize',10, ...
        'HandleVisibility','off');
end

hold(ax,'off');

title(ax,'F) Geometric mean amplitude');
xlabel(ax,'Subregion');
ylabel(ax,'Amplitude (\muV)');

legend(ax,bars, ...
    {'\mu_1 (noise)','\mu_2 (signal)'}, ...
    'Location','northeast', ...
    'Box','off');

% Fixed amplitude limits and raw-uV labels with log spacing.
ylim(ax,FIG.ampXLim);
yticks(ax,FIG.ampXTicks);
yticklabels(ax,cellstr(FIG.ampXTickLabels));

ax.YLimMode = 'manual';
ax.YTickMode = 'manual';

box(ax,'on');
ax.LineWidth = 1.3;
ax.FontSize = 16;

xtickangle(ax,35);
axis(ax,'square');

saveFig(fig,fullfile(figOutDir,"Mu1Mu2_BarChart.png"),FIG);
close(fig);
%% Print bar values for optional PowerPoint annotations

fprintf('\n--- Bar chart values in raw uV ---\n');
fprintf(['Values are geometric means; brackets show back-transformed ' ...
         'mean +/- SE endpoints from log10 space.\n\n']);

for i = 1:nRegions

    fprintf('%-8s  mu1: %.3f uV [%.3f, %.3f], n=%d; ', ...
        char(all_reg(i)), ...
        barMeans_uV(i,1), ...
        barLower_uV(i,1), ...
        barUpper_uV(i,1), ...
        barN(i,1));

    fprintf('mu2: %.3f uV [%.3f, %.3f], n=%d\n', ...
        barMeans_uV(i,2), ...
        barLower_uV(i,2), ...
        barUpper_uV(i,2), ...
        barN(i,2));
end
%% Subregion ANOVA + repeated-measures tests (with summary figures)
measures  = ["mu2","muNoise"];
statsXlsx = fullfile(figOutDir,"SubregionStats.xlsx");
if isfile(statsXlsx), delete(statsXlsx); end
rng(1,'twister');   % reproducible jitter

for mName = measures
    if mName == "mu2"
        useRow = hasLFP & mu2Valid & isfinite(gofTable.mu2);
        label = "\mu_2 (signal)"; tag = "mu2";
    else
        useRow = hasLFP & isfinite(gofTable.muNoise);
        label = "\mu_1 (noise)";  tag = "mu1";
    end

    S = table(gofTable.(mName)(useRow), ...
        categorical(gofTable.Subregion(useRow),all_reg), ...
        categorical(gofTable.fi(useRow)), ...
        'VariableNames',{'y','Subregion','Array'});
    S.Subregion = removecats(S.Subregion);
    regs = categories(S.Subregion); arrays = categories(S.Array); nR = numel(regs);
    fprintf('\n===== %s: %d electrode pairs, %d arrays, %d subregions =====\n', ...
        tag,height(S),numel(arrays),nR);
    if nR < 2, warning('%s: fewer than 2 subregions with data; skipping.',tag); continue; end

    pairs = nchoosek(1:nR,2); nP = size(pairs,1);
    PW = table(string(regs(pairs(:,1))),string(regs(pairs(:,2))), ...
        nan(nP,1),nan(nP,1),nan(nP,1),nan(nP,1), ...
        'VariableNames',{'GroupA','GroupB','Diff_log10','p_Tukey','p_RM_Bonf','p_LME_Holm'});
    for q = 1:nP
        PW.Diff_log10(q) = mean(S.y(S.Subregion==regs{pairs(q,1)})) - ...
                           mean(S.y(S.Subregion==regs{pairs(q,2)}));
    end
    OM = strings(0,5);   % Test | Statistic | p | Corrected p | Notes

    % ---------- (1) One-way ANOVA + Tukey-Kramer ----------
    [pA,tblA,stA] = anova1(S.y,S.Subregion,'off');
    eta2 = tblA{2,2}/tblA{4,2};
    OM(end+1,:) = ["One-way ANOVA (electrodes)", ...
        sprintf('F(%d,%d) = %.2f',tblA{2,3},tblA{3,3},tblA{2,5}), fmtP(pA), "—", ...
        sprintf('η² = %.3f, n = %d',eta2,height(S))];
    pMainTxt = "One-way ANOVA p = "+fmtP(pA);
    cA = multcompare(stA,'CriticalValueType','tukey-kramer','Display','off');
    gn = string(stA.gnames);
    for k = 1:size(cA,1)
        q = findPair(PW,gn(cA(k,1)),gn(cA(k,2)));
        if ~isempty(q), PW.p_Tukey(q) = cA(k,6); end
    end

    % ---------- (2) Repeated-measures ANOVA (arrays = subjects) ----------
    W = nan(numel(arrays),nR);
    for a = 1:numel(arrays)
        for s = 1:nR
            sel = S.Array==arrays{a} & S.Subregion==regs{s};
            if any(sel), W(a,s) = mean(S.y(sel)); end
        end
    end
    complete = all(isfinite(W),2); nComp = sum(complete);
    if nComp >= max(3,nR)
        try
            vn     = matlab.lang.makeValidName(regs(:)');
            wideT  = array2table(W(complete,:),'VariableNames',vn);
            within = table(categorical(regs(:),regs),'VariableNames',{'Subregion'});
            rm     = fitrm(wideT,sprintf('%s-%s ~ 1',vn{1},vn{end}),'WithinDesign',within);
            ranTbl = ranova(rm,'WithinModel','Subregion');
            OM(end+1,:) = ["Repeated-measures ANOVA (arrays)", ...
                sprintf('F(%g,%g) = %.2f',ranTbl.DF(1),ranTbl.DF(2),ranTbl.F(1)), ...
                fmtP(ranTbl.pValue(1)), ...
                "GG "+fmtP(ranTbl.pValueGG(1))+" / HF "+fmtP(ranTbl.pValueHF(1)), ...
                sprintf('%d complete arrays',nComp)];
            rmPost = multcompare(rm,'Subregion','ComparisonType','bonferroni');
            for k = 1:height(rmPost)
                q = findPair(PW,string(rmPost.Subregion_1(k)),string(rmPost.Subregion_2(k)));
                if ~isempty(q), PW.p_RM_Bonf(q) = rmPost.pValue(k); end
            end
            writetable(ranTbl,statsXlsx,'Sheet',char(tag+"_RMANOVA"),'WriteRowNames',true);
        catch ME
            msg = string(ME.message); if strlength(msg) > 40, msg = extractBefore(msg,41)+"…"; end
            OM(end+1,:) = ["Repeated-measures ANOVA (arrays)","failed","—","—",msg];
        end
    else
        OM(end+1,:) = ["Repeated-measures ANOVA (arrays)","not run","—","—", ...
            sprintf('only %d/%d arrays have all subregions',nComp,numel(arrays))];
    end

    % ---------- (3) Linear mixed model: y ~ Subregion + (1|Array) ----------
    if numel(arrays) >= 2
        lme  = fitlme(S,'y ~ Subregion + (1|Array)');
        aLme = anova(lme,'DFMethod','satterthwaite');
        it   = find(strcmp(aLme.Term,'Subregion'),1);
        OM(end+1,:) = ["Mixed model y ~ Subregion + (1|Array)", ...
            sprintf('F(%d,%.1f) = %.2f',aLme.DF1(it),aLme.DF2(it),aLme.FStat(it)), ...
            fmtP(aLme.pValue(it)),"Satterthwaite df",sprintf('%d arrays',numel(arrays))];
        pMainTxt = "Mixed model p = "+fmtP(aLme.pValue(it));
        cn = string(lme.CoefficientNames);
        pv = nan(nP,1);
        for q = 1:nP
            H = zeros(1,numel(cn));
            H(cn=="Subregion_"+regs{pairs(q,1)}) =  1;   % reference level -> no match
            H(cn=="Subregion_"+regs{pairs(q,2)}) = -1;
            pv(q) = coefTest(lme,H,0,'DFMethod','satterthwaite');
        end
        PW.p_LME_Holm = holmAdjust(pv);
    end

    % ---------- spreadsheet ----------
    writetable(array2table(OM,'VariableNames',{'Test','Statistic','p','CorrectedP','Notes'}), ...
        statsXlsx,'Sheet',char(tag+"_Omnibus"));
    writetable(PW,statsXlsx,'Sheet',char(tag+"_Pairwise"));
    disp(OM); disp(PW)

    % p-values used for the matrix and the Sig. column
    pUse = PW.p_LME_Holm; srcTxt = "mixed model, Holm-adjusted";
    if all(isnan(pUse)), pUse = PW.p_Tukey; srcTxt = "Tukey-Kramer"; end

    % ================= FIGURE A: data + p-value matrix =================
    figA = figure('Color','w','Position',[50 50 round([1800 850]*FIG.renderScale)]);
    tl = tiledlayout(figA,1,2,'TileSpacing','compact','Padding','compact');

    ax1 = nexttile(tl); hold(ax1,'on')
    cols = lines(nR);
    for s = 1:nR
        ys = S.y(S.Subregion==regs{s});
        xj = s + 0.3*(rand(numel(ys),1)-0.5);
        scatter(ax1,xj,10.^ys,30,cols(s,:),'filled','MarkerFaceAlpha',0.5);
        m = mean(ys); se = std(ys)/sqrt(numel(ys));
        errorbar(ax1,s,10^m,10^m-10^(m-se),10^(m+se)-10^m,'k','LineWidth',3, ...
            'CapSize',15,'Marker','s','MarkerSize',10,'MarkerFaceColor','k');
        text(ax1,s,FIG.ampXLim(2),"n="+numel(ys),'HorizontalAlignment','center', ...
            'VerticalAlignment','top','FontSize',10);
    end
    hold(ax1,'off')
    ax1.YScale = 'log'; ylim(ax1,FIG.ampXLim);
    yticks(ax1,FIG.ampXTicks); yticklabels(ax1,FIG.ampXTickLabels);
    xlim(ax1,[0.5 nR+0.5]); xticks(ax1,1:nR); xticklabels(ax1,regs);
    ylabel(ax1,'Amplitude (\muV)');
    title(ax1,label+": electrodes, geometric mean ± SE"); subtitle(ax1,pMainTxt);
    box(ax1,'on'); ax1.LineWidth = 2; ax1.FontSize = 10;

    ax2 = nexttile(tl);
    Pm = nan(nR);
    for q = 1:nP, Pm(pairs(q,2),pairs(q,1)) = pUse(q); end
    Pc = Pm; Pc(Pc < 1e-4) = 1e-4;
    hI = imagesc(ax2,-log10(Pc)); hI.AlphaData = ~isnan(Pm);
    colormap(ax2,flipud(hot)); caxis(ax2,[0 4]);
    cb = colorbar(ax2); cb.Label.String = '-log_{10}(p)'; cb.Ticks = 0:4;
    for q = 1:nP
        if isnan(pUse(q)), continue; end
        v = -log10(max(pUse(q),1e-4)); tc = 'k'; if v > 2.5, tc = 'w'; end
        cellLbl = {char(fmtP(pUse(q))); char(sigStars(pUse(q)))};   % 2-line label, any lengths
        text(ax2,pairs(q,1),pairs(q,2),cellLbl, ...
            'HorizontalAlignment','center','Color',tc,'FontSize',10,'FontWeight','bold');
    end
    xticks(ax2,1:nR); xticklabels(ax2,regs); yticks(ax2,1:nR); yticklabels(ax2,regs);
    xlim(ax2,[0.5 nR-0.5]); ylim(ax2,[1.5 nR+0.5]);
    axis(ax2,'square'); ax2.TickLength = [0 0]; ax2.FontSize = 10; box(ax2,'on');
    title(ax2,"Pairwise post-hoc p ("+srcTxt+")");
    title(tl,label+" across subregions",'FontWeight','bold');
    scaleFigureFonts(figA,FIG.fontScaleSaved);
    saveFig(figA,fullfile(figOutDir,"ANOVA Summary "+tag+".png"),FIG);

    % ================= FIGURE B: results tables =================
    figB = figure('Color','w','Position',[50 50 round([1800 1000]*FIG.renderScale)]);
    axT = axes(figB,'Position',[0 0 1 1]); axis(axT,'off'); xlim(axT,[0 1]); ylim(axT,[0 1]); hold(axT,'on')
    text(axT,0.02,0.96,label+" across subregions: omnibus tests",'FontSize',12,'FontWeight','bold');
    yNext = drawTextTable(axT,["Test","Statistic","p","Corrected p","Notes"], ...
        OM,0.89,0.045,[0.30 0.16 0.09 0.20 0.25],9);
    text(axT,0.02,yNext-0.05,"Pairwise post-hoc comparisons (A − B, log_{10} \muV)", ...
        'FontSize',12,'FontWeight','bold');
    body = [PW.GroupA+" vs "+PW.GroupB, compose("%.3f",PW.Diff_log10), ...
        compose("%.2f×",10.^PW.Diff_log10), fmtP(PW.p_Tukey), fmtP(PW.p_RM_Bonf), ...
        fmtP(PW.p_LME_Holm), sigStars(pUse)];
    yEnd = drawTextTable(axT,["Comparison","Δ log10","Fold (A/B)","Tukey p", ...
        "RM Bonferroni p","Mixed-model Holm p","Sig."],body,yNext-0.11,0.04, ...
        [0.22 0.10 0.11 0.12 0.15 0.18 0.08],9);
    text(axT,0.02,yEnd-0.04,"Sig. uses "+srcTxt+".  * p<0.05, ** p<0.01, *** p<0.001, " + ...
        "ns = not significant, n/a = test not run.",'FontSize',8,'Interpreter','none');
    hold(axT,'off')
    scaleFigureFonts(figB,FIG.fontScaleSaved);
    saveFig(figB,fullfile(figOutDir,"ANOVA Table "+tag+".png"),FIG);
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
G  = P.FIG.gmm;
lw = G.plotLine;
fig = figure('Visible','off','Color','w','Units','pixels','Position',[100 100 1400 1200]);
ax = axes(fig); hold(ax,'on')

pdfVals = histcounts(x,edgesLog,'Normalization','pdf');
histogram(ax,'BinEdges',10.^edgesLog,'BinCounts',pdfVals, ...
    'FaceColor',[0.55 0.78 1.00],'EdgeColor',[0.10 0.25 0.40], ...
    'FaceAlpha',0.65,'DisplayName','Observed data');

pad = max(0.1*range(x),0.1);
xg  = linspace(min(x)-pad,max(x)+pad,2000)';
uv  = 10.^xg;
drewMu2 = ~isempty(C) && C.valid;

xline(ax,P.minMu2_uV,'k:','LineWidth',lw/2, ...
    'DisplayName',sprintf('\\mu_2 floor (%.1f \\muV)',P.minMu2_uV));
yline(ax,P.tailMinDensity,':','Color',[0.4 0.4 0.4],'LineWidth',lw/2, ...
    'DisplayName',sprintf('Tail density %.2f',P.tailMinDensity));

if drewMu2
    dN = noiseDensity(M,xg);
    dS = M.w2*normpdf(xg,M.mu2,M.sd2);
    plot(ax,uv,dN,'b-','LineWidth',lw,'DisplayName', ...
        sprintf('Noise: \\mu_1 = %.2f \\muV (%d comp.)',10^M.muN,numel(M.noiseIdx)));
    plot(ax,uv,dS,'r-','LineWidth',lw,'DisplayName', ...
        sprintf('Signal: \\mu_2 = %.1f \\muV',10^M.mu2));
    plot(ax,uv,dN+dS,'k--','LineWidth',0.67*lw,'DisplayName','Total model');
    xline(ax,10^M.muN,'b:','LineWidth',lw/2,'HandleVisibility','off');
    xline(ax,10^M.mu2,'r:','LineWidth',lw/2,'HandleVisibility','off');
    if isfinite(M.bnd)
        xline(ax,10^M.bnd,'m-','LineWidth',lw, ...
            'DisplayName',sprintf('Boundary = %.1f \\muV',10^M.bnd));
    end
    statusLines = "PASS (" + C.validBy + "; " + M.src + ")";
    statTxt = sprintf('\\mu_1 = %.2f \\muV,  \\mu_2 = %.1f \\muV,  w_2 = %.3f', ...
        10^M.muN,10^M.mu2,M.w2);
else
    plot(ax,uv,normpdf(xg,muK1,sdK1),'b-','LineWidth',lw, ...
        'DisplayName',sprintf('\\mu_1 (single Gaussian) = %.2f \\muV',10^muK1));
    xline(ax,10^muK1,'b:','LineWidth',lw/2,'HandleVisibility','off');
    if isempty(C), ft = "all fits failed"; else, ft = C.failedText; end
    parts = split(string(ft),", ");
    parts(1) = "FAIL: " + parts(1);
    statusLines = wrapList(parts,50);          % lower 50 if lines still overflow
    statTxt = sprintf('\\mu_1 = %.2f \\muV,  SD_1 = %.3f log_{10}',10^muK1,sdK1);
end
tailTxt = sprintf('Tail: %.0f%% of bins above floor have pdf \\geq %.2f', ...
    100*T.fracDense,P.tailMinDensity);

title(ax,cellstr([string(name); statusLines(:); string(statTxt); string(tailTxt)]));
applyAmpAxis(ax,P.FIG);
applyPdfAxis(ax,P);
xlabel(ax,'Amplitude (\muV)');
ylabel(ax,'Probability Density (per log_{10} \muV)');
legend(ax,'show');
box(ax,'on'); hold(ax,'off')
styleAxes(ax,G);
layoutPlotLegendInside(ax,G.plotPx,G.legend);   % must be last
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

function y = gpdf(x,m,s)
% Normal pdf with implicit expansion (x column, m/s row -> one column per curve)
y = exp(-0.5*((x-m)./s).^2)./(sqrt(2*pi)*s);
end

function G = regionGaussian(mu,sd,w,mode)
ok = isfinite(mu) & isfinite(sd) & isfinite(w);
mu = mu(ok); sd = sd(ok); w = w(ok);
G = struct('mu',NaN,'sd',NaN,'w',NaN,'n',numel(mu),'note',"");
if isempty(mu), return; end
G.mu = mean(mu);
if mode == "pooled"
    G.sd = sqrt(mean(sd.^2) + var(mu,1)); G.w = mean(w); G.note = "pooled SD";
elseif numel(mu) >= 2 && var(mu) > 0
    G.sd = std(mu); G.w = max(w); G.note = "SD across electrodes";
else
    G.sd = sd(1);   G.w = w(1);   G.note = "single electrode, own SD";
end
end

function q = findPair(PW,a,b)
q = find((PW.GroupA==a & PW.GroupB==b) | (PW.GroupA==b & PW.GroupB==a),1);
end

function s = fmtP(p)
s = strings(size(p));
for k = 1:numel(p)
    if isnan(p(k)),     s(k) = "n/a";
    elseif p(k) < 0.001, s(k) = "<0.001";
    else,                s(k) = sprintf('%.3f',p(k)); end
end
end

function s = sigStars(p)
s = strings(size(p));
for k = 1:numel(p)
    if isnan(p(k)),      s(k) = "";
    elseif p(k) < 0.001, s(k) = "***";
    elseif p(k) < 0.01,  s(k) = "**";
    elseif p(k) < 0.05,  s(k) = "*";
    else,                s(k) = "ns"; end
end
end

function yEnd = drawTextTable(ax,hdr,body,yTop,rowH,colW,fs)
colW = colW(:)'/sum(colW)*0.96;
xL = 0.02 + [0 cumsum(colW(1:end-1))];
nC = numel(hdr);
text(ax,xL,repmat(yTop,1,nC),cellstr(hdr),'FontWeight','bold','FontSize',fs, ...
    'Interpreter','none','VerticalAlignment','middle');
line(ax,[0.02 0.98],[1 1]*(yTop-rowH/2),'Color','k','LineWidth',1.5);
for r = 1:size(body,1)
    y = yTop - r*rowH;
    if mod(r,2) == 0
        patch(ax,[0.02 0.98 0.98 0.02],[y-rowH/2 y-rowH/2 y+rowH/2 y+rowH/2], ...
            [0.94 0.94 0.94],'EdgeColor','none');
    end
    text(ax,xL,repmat(y,1,nC),cellstr(body(r,:)),'FontSize',fs, ...
        'Interpreter','none','VerticalAlignment','middle');
end
yEnd = yTop - size(body,1)*rowH - rowH/2;
line(ax,[0.02 0.98],[yEnd yEnd],'Color','k','LineWidth',1.5);
end

function styleAxes(ax,S)
% Apply explicit font sizes and line widths from FIG.gmm or FIG.bar.
% The order matters: setting ax.FontSize resets the label, title and legend sizes.
ax.FontSize = S.tick;
ax.LabelFontSizeMultiplier = 1;
ax.TitleFontSizeMultiplier = 1;
ax.XLabel.FontSize = S.label;
ax.YLabel.FontSize = S.label;
ax.Title.FontSize  = S.title;
if isfield(S,'subtitle') && isprop(ax,'Subtitle')
    ax.Subtitle.FontSize = S.subtitle;
end
ax.LineWidth = S.axLine;
if ~isempty(ax.Legend), ax.Legend.FontSize = S.legend; end
setappdata(ancestor(ax,'figure'),'fontsScaled',true);   % stop scaleFigureFonts from doubling these
end

function lines = wrapList(parts,maxChars)
% Join comma-separated items into lines no longer than maxChars characters.
lines = strings(0,1); cur = "";
for k = 1:numel(parts)
    if cur == "", cand = parts(k); else, cand = cur + ", " + parts(k); end
    if strlength(cand) > maxChars && cur ~= ""
        lines(end+1,1) = cur; cur = parts(k);
    else
        cur = cand;
    end
end
if cur ~= "", lines(end+1,1) = cur; end
end

function layoutPlotLegend(ax,plotPx,fs,padTop)
% Fixed-size plot box, one-column legend to its right, figure sized to fit.
% Call this LAST, after styleAxes / scaleFigureFonts.
if nargin < 4, padTop = 40; end   % extra room above the title (px)
fig = ancestor(ax,'figure');
fig.Units = 'pixels';
fig.PaperPositionMode = 'auto';
pad = 30;    % outer margin (px)
gap = 40;    % space between plot and legend (px)

lgd = ax.Legend;
if ~isempty(lgd)
    lgd.FontSize      = fs;
    lgd.ItemTokenSize = [20 12];
    lgd.NumColumns    = 1;
    lgd.Location      = 'none';
    lgd.Units         = 'pixels';
    lgd.Box           = 'on';
end

% Start with a large temporary canvas so nothing is clipped while measuring
scr = get(groot,'ScreenSize');
fig.Position(3:4) = min([plotPx(1)+600, plotPx(2)+400], scr(3:4)-50);
ax.Units = 'pixels';
ax.PositionConstraint = 'innerposition';   % before R2020a: ax.ActivePositionProperty = 'position';
ax.InnerPosition = [pad pad plotPx];
drawnow
ti = ax.TightInset;                        % [left bottom right top] in px

% Measure the title itself (multi-line titles are often underestimated)
oldU = ax.Title.Units;
ax.Title.Units = 'pixels';
ext = ax.Title.Extent;                     % relative to the axes' bottom-left corner
ax.Title.Units = oldU;
topNeed = max(ti(4), ext(2) + ext(4) - plotPx(2));

left   = ti(1) + pad;
bottom = ti(2) + pad;
ax.InnerPosition = [left bottom plotPx];

figW = left + plotPx(1) + ti(3) + pad;
figH = bottom + plotPx(2) + topNeed + padTop;

if ~isempty(lgd)
    drawnow
    lp   = lgd.Position;
    lgdX = left + plotPx(1) + ti(3) + gap;
    lgdY = max(pad, bottom + plotPx(2) - lp(4));   % top-aligned with the plot
    lgd.Position = [lgdX lgdY lp(3) lp(4)];
    figW = lgdX + lp(3) + pad;
    figH = max(figH, lgdY + lp(4) + pad);
end
fig.Position(3:4) = [figW figH];

% Second pass: re-measure after the resize and grow the top if needed
drawnow
ti2 = ax.TightInset;
needH = bottom + plotPx(2) + ti2(4) + padTop;
if needH > fig.Position(4)
    fig.Position(4) = needH;
end

% Warn if the figure is taller than the screen (Windows may clip it)
scr = get(groot,'ScreenSize');
if fig.Position(4) > scr(4) || fig.Position(3) > scr(3)
    warning(['Figure (%d x %d px) is larger than the screen (%d x %d px) and may be clipped. ' ...
        'Reduce plotPx or the title font size.'], ...
        round(fig.Position(3)),round(fig.Position(4)),scr(3),scr(4));
end
end

function S = scaleSizes(S,s)
% Multiply every size field (pixels, points, line widths) by s.
for f = ["figPx","plotPx","tick","label","title","subtitle", ...
         "legend","nLabel","axLine","plotLine"]
    if isfield(S,f)
        if endsWith(f,"Px"), S.(f) = round(S.(f)*s); else, S.(f) = S.(f)*s; end
    end
end
end

function saveFig(fig,file,FIG)
% Save at a fixed DPI: PNG pixels = figure size in inches x exportDPI.
fig.PaperPositionMode = 'auto';
print(fig,file,'-dpng',sprintf('-r%d',FIG.exportDPI));
end

function layoutPlotLegendInside(ax,plotPx,fs)
% Keep the existing title/axis sizing, but move the legend into the plot
% and remove the canvas width reserved for an outside legend.

layoutPlotLegend(ax,plotPx,fs);

fig = ancestor(ax,'figure');
fig.Units = 'pixels';
ax.Units = 'pixels';

plotBox = ax.InnerPosition;  % [left bottom width height] in pixels
lgd = ax.Legend;

if ~isempty(lgd)
    lgd.Units = 'pixels';
    lgd.Location = 'none';
    lgd.FontSize = fs;
    drawnow
    legendSize = lgd.Position(3:4);
end

% Remove the outside-legend column while retaining room for axis labels.
rightInset = ax.TightInset(3);
outerPad = 30;
fig.Position(3) = ceil(plotBox(1) + plotBox(3) + rightInset + outerPad);

% Preserve the original plot-box dimensions after resizing.
ax.InnerPosition = plotBox;

if ~isempty(lgd)
    gap = 12;
    lgd.Position = [ ...
        plotBox(1) + plotBox(3) - legendSize(1) - gap, ...
        plotBox(2) + plotBox(4) - legendSize(2) - gap, ...
        legendSize(1), legendSize(2)];
end

drawnow
end