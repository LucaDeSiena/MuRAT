%% MURAT_PLOT Creates files for visualization in Matlab
function Murat      =   Murat_plot(Murat)

% Refactored input unpacking and preallocation
s               =   Murat.input;
QcM             =   s.QcMeasurement;

% Importing all the necessary inputs and data for plotting
FLabel          =   s.label;
origin          =   s.origin;
ending          =   s.end;
x               =   s.x;
y               =   s.y;
z               =   s.z;
sections        =   s.sections;
cf              =   s.centralFrequency;
tWm             =   s.codaWindow;
vS              =   s.averageVelocityS;
tl              =   s.bodyWindow;
PlotRays        =   s.PlotRays;
PlotTests       =   s.PlotTests;
PlotResults     =   s.PlotResults;
PlotCheckers    =   s.PlotCheckers;
PlotSpikes      =   s.PlotSpikes;
CoordGrid       =   s.DDcoordinates;

luntot          =   Murat.rays.totalLengthRay;
rma             =   Murat.rays.raysPlot;
time0           =   Murat.rays.travelTime;
evstDegrees     =   Murat.rays.locationsDeg;
retainPeakDelay =   Murat.PD.retainPeakDelay;
rayChPD         =   Murat.PD.raysPeakDelay;
fitrobust       =   Murat.PD.fitrobust;
peakData        =   Murat.PD.peakDelay;
modv_pd         =   Murat.PD.modvPeakDelay;
Qm              =   Murat.Qc.inverseQc;
retainQc        =   Murat.Qc.retainQc;
Ac_i            =   Murat.Qc.inversionMatrixQc;
RZZ             =   Murat.Qc.uncertaintyQc;
residualQc      =   Murat.Qc.residualRedQc;
tCoda           =   Murat.Qc.tCoda;
ray_crosses_Qc  =   Murat.Qc.raysQc;
modv_Qc         =   Murat.Qc.modvQc;
retainQ         =   Murat.Q.retainQ;
modv_Q          =   Murat.Q.modvQ;
energyRatio     =   Murat.Q.energyRatioBodyCoda;
codaNoiseRatio  =   Murat.Q.energyRatioCodaNoise;
Dinv            =   Murat.Q.estimatedDiffusion;

sTitle          =   18;

lMF             =   size(rayChPD);
sections(3)     =   sections(3)/1000;

folderfiles = 'matfiles'; % Folder used to store interpolated and original models in .mat format
folderfilespath =   fullfile(FLabel,folderfiles);

% Make sure every output sub-folder exists. They may be missing if the
% empty ones were already removed (e.g. when re-plotting with
% Murat_plotMore), and savefig fails on a missing folder.
plotSubdirs     =   {folderfiles, 'Rays', 'Tests/PeakDelay', 'Tests/Qc', ...
    'Tests/Q', 'Results', 'Results/PeakDelay', 'Results/Qc', 'Results/Q', ...
    'Checkerboard/PD', 'Checkerboard/Qc', 'Checkerboard/Q', ...
    'Spike/Qc', 'Spike/Q'};
for i = 1:numel(plotSubdirs)
    if ~isfolder(fullfile(FLabel, plotSubdirs{i}))
        mkdir(fullfile(FLabel, plotSubdirs{i}));
    end
end

%% PLOTS - coverage and sensitivity
evst            =  [evstDegrees(:,1:2) -evstDegrees(:,3)/1000 ...
    evstDegrees(:,4:5) evstDegrees(:,6)/1000];

avQcFreq        =   zeros(2,lMF(2));

% small helper to build and save path once
makePath = @(varargin) fullfile('./', FLabel, varargin{:});

for k = 1:lMF(2)
    %%
    cf_k        =   cf(k);
    fcName      = strrep(num2str(cf_k),'.','_');
    rtpdk       =   retainPeakDelay(:,k);
    rtQk        =   retainQ(:,k);
    rtQck       =   retainQc(:,k);
    rcQck       =   ray_crosses_Qc(:,k);
    modv_pd_k   =   modv_pd(:,:,k);
    modv_Qc_k   =   modv_Qc(:,:,k);
    modv_Q_k    =   modv_Q(:,:,k);
    [X,Y,Z1,mPD]=   Murat_fold(x,y,z,modv_pd_k(:,4));
    [~,~,~,mQc] =   Murat_fold(x,y,z,modv_Qc_k(:,4));
    [~,~,~,mQ]  =   Murat_fold(x,y,z,modv_Q_k(:,4));
    Z           =   Z1/1000;
    evst_Qc     =   evst(rtQck,:);
    evst_pd     =   evst(rtpdk,:);
    evst_Q      =   evst(rtQk,:);
    Qm_k        =   Qm(rtQck,k);
    RZZ_k       =   RZZ(rtQck,k);
    wQc_k       =   Murat_weightQc(RZZ_k,QcM);
    avQcFreq(1,k)   =   sum(wQc_k.*Qm_k)/sum(wQc_k);
    avQcFreq(2,k)   =   std(Qm_k);
    
    if PlotRays == 1
    % Murat_plot starts plotting the ray distribution if asked by the user.
    % It stores  the files in the corresponding folder.
    storeFolder =   'Rays';
    
    % Peak Delay rays
    FName_peakDelay = ['Rays_PeakDelay_' fcName '_Hz'];
    rma_pd      = rma(:,2:4,rtpdk)/1000;
    
    rays_peakDelay  =   Murat_imageRays(rma_pd,origin,ending,evst_pd,...
        x,y,z,FName_peakDelay);
    saveFigureAsImage(makePath(storeFolder, FName_peakDelay));   
    close(rays_peakDelay)
    
    %%
    % The next figure shows the rays for the total attenuation (Q)
    FName_Q     =   ['Rays_Q_' fcName '_Hz'];
    rma_Q       =   rma(:,2:4,rtQk)/1000;
    
    rays_Q      =   Murat_imageRays(rma_Q,origin,ending,evst_Q,x,y,z,...
        FName_Q);
    saveFigureAsImage(makePath(storeFolder, FName_Q));
    close(rays_Q)

    end
    % Tests
    % In this section Murat_plot makes checks on the three parameters.
    % These plots are always visualised. They check that:
    % (1) Qc is constant with ray length - also computes weighted average;
    % (2) peak delays increase with travel time;
    % (3) amplitude ratios decay with hypocentral distance.
    % These plots are used to select measurements and understand how well
    % they follow the assumptions.

    if PlotTests == 1
    
    % Qc test
    storeFolder =   fullfile('Tests','Qc');
    
    residualQc_k=   residualQc(k);
    luntot_Qc   =   luntot(rtQck)/1000;
    Ac          =   Ac_i(rtQck,rcQck);

    

    Qc_title    =   ['Qc check ' fcName ' Hz'];
    Qc_analysis =   Murat_imageCheckQc(Qm_k,wQc_k,residualQc_k,...
        luntot_Qc,Ac,sTitle,Qc_title);
    p           =   makePath(storeFolder, ['Qc_analysis_' fcName '_Hz']);
    saveFigureAsImage(p);
    savefig(Qc_analysis, [p '.fig']);
    close(Qc_analysis);
    
    % Peak delay test
    storeFolder =   fullfile('Tests','PeakDelay');
    peakData_k  =   peakData(rtpdk,k);
    fitrobust_k =   fitrobust(:,k);
    time0PD     =   time0(rtpdk);

    pd_title    =   ['Peak Delay check ' fcName ' Hz'];
    pd_analysis =   Murat_imageCheckPeakDelay(time0PD,fitrobust_k,...
        peakData_k,sTitle,pd_title);
    p           = makePath(storeFolder, ['PD_analysis_' fcName '_Hz']);
    saveFigureAsImage(p);
    savefig(pd_analysis, [p '.fig']);
    close(pd_analysis);

    % Coda normalization test
    storeFolder =   fullfile('Tests','Q');
    mask        =   rtQk & rtQck;
        
    energyRatio_k   =   energyRatio(mask,k);
    Ed_k        =   energyRatio_k./codaNoiseRatio(mask,k);
    Qc_k        =   Qm(mask,k);
    luntot_k    =   luntot(mask);
    time0_k     =   time0(mask);
    rapsp_k     =   energyRatio(mask,k);
    tCm         =   tCoda(mask,k);
    l           =   luntot_k/1000;
    te          =   tCm + tWm;

    CNTitle     =   ['Coda Normalization check ' fcName ' Hz'];
    % Diffusion constant used in the inversion (theoretical or estimated)
    [d0, Q0]    =  Murat_lsqlinQmean(cf_k,l,time0_k,rapsp_k,Qc_k, tCm, te,...
        vS, tl, Dinv(k));
    CN_analysis =   Murat_imageCheckCN(time0_k,Q0,d0,Ed_k,CNTitle);
    p           =   makePath(storeFolder,['CN_analysis_' fcName '_Hz']);
    saveFigureAsImage(p);
    savefig(CN_analysis, [p '.fig']);
    close(CN_analysis);

    end

    % PLOT - RESULTS
    if PlotResults == 1
    % Set up matrices. The points are set to the upper SW vertices to
    % work with the function "slice". All stored in the sub-folder.
    storeFolder = fullfile('Results','PeakDelay');
    
    % Plots peak delays only keeping cells with more than 'factor'% of data
    % using interpolation defined by 'divi'.
    divi            =   5;
    factor          =   5;
    pos_vals        =   mPD(mPD >= 0);
    neg_vals        =   mPD(mPD < 0);
    if isempty(pos_vals), max_pos = 0; else, max_pos = max(pos_vals); end
    if isempty(neg_vals), max_neg = 0; else, max_neg = min(neg_vals); end
    thresholdPlus   =   (max_pos / 100) * factor;
    thresholdMinus  =   (max_neg / 100) * factor;  
    keepBinsPositive= mPD > thresholdPlus;  
    keepBinsNegative= mPD < thresholdMinus; 
    keep_bins       = keepBinsPositive | keepBinsNegative; 
    
    mPDRed          =   mPD.*keep_bins;

    FName_PDMap     =   ['Peak-Delay-3D_' fcName '_Hz_'];
    [peakDelaymapRed,pd_inter,~,~,~,Xi,Yi,Zi] =   Murat_image3D(X,Y,Z,...
        mPDRed,redblue,sections,evst_pd,x,y,z,divi,FName_PDMap);
    title('Peak-delay variations','FontSize',sTitle,...
        'FontWeight','bold','Color','k');
    Murat_saveFigures(peakDelaymapRed, makePath(storeFolder, FName_PDMap));

    % interpolated and non-interpolated mat output
    saveModelPair(folderfilespath, 'PD', fcName, X, Y, Z, mPDRed, ...
        'mPDRed', Xi, Yi, Zi, pd_inter, 'pd_inter');

    % Qc results
    storeFolder     =   fullfile('Results','Qc');
    FName_QcMap     =   ['Qc-3D_' fcName '_Hz'];
    [Qcmap,qc_inter,~,~,~,Xi,Yi,Zi] =   Murat_image3D(X,Y,Z,mQc,...
        turbo,sections,evst_Qc,x,y,z,divi,FName_QcMap);
    title('Coda attenuation','FontSize',sTitle,'FontWeight','bold',...
        'Color','k');
    
    Murat_saveFigures(Qcmap, makePath(storeFolder, FName_QcMap));
        
    % interpolated and non-interpolated mat output
    saveModelPair(folderfilespath, 'Qc', fcName, X, Y, Z, mQc, ...
        'mQc', Xi, Yi, Zi, qc_inter, 'qc_inter');

    %%
    % Q results
    storeFolder     =   fullfile('Results','Q');
    FName_QMap      =   ['Q-3D_' fcName '_Hz'];
    [Qmap,q_inter,~,~,~,Xi,Yi,Zi] =   Murat_image3D(X,Y,Z,mQ,hot,...
        sections,evst_Q,x,y,z,divi,FName_QMap);
    title('Total attenuation variations','FontSize',sTitle,...
        'FontWeight','bold','Color','k');
    Murat_saveFigures(Qmap, makePath(storeFolder, FName_QMap));

    % interpolated and non-interpolated mat output
    saveModelPair(folderfilespath, 'Q', fcName, X, Y, Z, mQ, ...
        'mQ', Xi, Yi, Zi, q_inter, 'q_inter');

    end

    %CHECKERBOARDS and HIT MAPS
    % In this section Murat_plot shows the hit map for peak delays and
    % checkerboard tests for Q and Qc.
    if PlotCheckers == 1
    
    storeFolder =   fullfile('Checkerboard','PD');
    FName_PDC   =   ['PD-HitMap_' fcName '_Hz'];
    rPD         =   modv_pd_k(:,5);
    Murat_hitmap(CoordGrid,rPD,sections, evst_pd, makePath(storeFolder, FName_PDC));

    storeFolder =   fullfile('Checkerboard','Qc');
        
    [~,~,~,check_inputQc]   =   Murat_fold(x,y,z,modv_Qc_k(:,6));
    [~,~,~,check_outputQc]  =   Murat_fold(x,y,z,modv_Qc_k(:,7));
    [~,~,~,check_inputQ]    =   Murat_fold(x,y,z,modv_Qc_k(:,6));
    [~,~,~,check_outputQ]   =   Murat_fold(x,y,z,modv_Q_k(:,7));
    
    FName_QcC   =   ['Qc-Checkerboard_' fcName '_Hz'];
    Qc_check    =   myfig(FName_QcC);

    subplot(1,2,1)
    Murat_image3D_2panels(X,Y,Z,check_inputQc,'bone',sections,...
        evst_Qc,x,y,z);
    title('Input checkerboard Qc','FontSize',sTitle,...
        'FontWeight','bold','Color','k');

    subplot(1,2,2)
    Murat_image3D_2panels(X,Y,Z,check_outputQc,...
        'bone',sections,evst_Qc,x,y,z);
    title('Output checkerboard Qc','FontSize',sTitle,...
        'FontWeight','bold','Color','k');

    Murat_saveFigures_2panels(Qc_check,makePath(storeFolder,FName_QcC));

    %Checkerboard Q: Input and Output
    storeFolder     =   fullfile('Checkerboard','Q');
    FName_QCheck    =   ['Q-Checkerboard_' fcName '_Hz'];
    Q_check         =   myfig(FName_QCheck);

    subplot(1,2,1)
    Murat_image3D_2panels(X,Y,Z,check_inputQ,...
        'bone',sections,evst_Q,x,y,z);
    title('Input checkerboard Q','FontSize',sTitle,...
        'FontWeight','bold','Color','k');

    subplot(1,2,2)
    Murat_image3D_2panels(X,Y,Z,check_outputQ,...
        'bone',sections,evst_Q,x,y,z);
    title('Output checkerboard Q',...
        'FontSize',sTitle,'FontWeight','bold','Color','k');
    Murat_saveFigures_2panels(Q_check,makePath(storeFolder, FName_QCheck));
    
    end
    %SPIKES
    
    % In this section Murat_plot shows input and output of the spike tests
    % for Q and Qc.
    
    if PlotSpikes == 1

    [~,~,~,spike_inQc]   =   Murat_fold(x,y,z,modv_Qc_k(:,8));
    [~,~,~,spike_outQc]  =   Murat_fold(x,y,z,modv_Qc_k(:,9));
    [~,~,~,spike_inQ]    =   Murat_fold(x,y,z,modv_Qc_k(:,8));
    [~,~,~,spike_outQ]   =   Murat_fold(x,y,z,modv_Q_k(:,9));

    % Spike Qc: Input and Output
    storeFolder     =   fullfile('Spike','Qc');
    FNameQcSpike    =   ['Qc-Spike_' fcName '_Hz'];
    Qc_spike        =   myfig(FNameQcSpike);

    subplot(1,2,1)
    Murat_image3D_2panels(X,Y,Z,spike_inQc,winter,sections,evst_Qc,x,y,z);
    title('Input spike Qc','FontSize',sTitle,...
        'FontWeight','bold','Color','k');
    subplot(1,2,2)
    Murat_image3D_2panels(X,Y,Z,spike_outQc,...
        winter,sections,evst_Qc,x,y,z);
    title('Output spike Qc','FontSize',sTitle,...
        'FontWeight','bold','Color','k');

    Murat_saveFigures_2panels(Qc_spike,makePath(storeFolder,FNameQcSpike));

    % Spike Q: Input and Output
    storeFolder     =   fullfile('Spike','Q');
    FNameQSpike     =   ['Q-Spike_' fcName '_Hz'];
    Q_spike         =   myfig(FNameQSpike);

    subplot(1,2,1)
    Murat_image3D_2panels(X,Y,Z,spike_inQ,hot,sections,evst_Q,x,y,z);
    title('Input spike Q','FontSize',sTitle,...
        'FontWeight','bold','Color','k');
    subplot(1,2,2)
    Murat_image3D_2panels(X,Y,Z,spike_outQ,...
        hot,sections,evst_Q,x,y,z);
    title('Output spike Q','FontSize',sTitle,...
        'FontWeight','bold','Color','k');

    Murat_saveFigures_2panels(Q_spike,makePath(storeFolder,FNameQSpike));
    end
end

% Final figure is the Qc vs frequency relation
Murat.Qc.averageQcFrequency = avQcFreq;
Qcf_title = 'Qc vs Frequency';
Murat_imageQcFrequency(cf, avQcFreq, sTitle, Qcf_title);
saveFigureAsImage(makePath('Results', 'Qc_vs_frequency'));
close all;

% End of the run: remove every empty sub-folder of the output folder
Murat_removeEmptyFolders(FLabel);

end

function saveModelPair(folder, prefix, fcName, X, Y, Z, V, varName, ...
    Xi, Yi, Zi, Vi, varNameInter)
% Saves <prefix>_not_inter_<f>_Hz.mat (inversion grid, X/Y/Z) and
% <prefix>_inter_<f>_Hz.mat (refined grid from Murat_image3D, Xi/Yi/Zi),
% after checking that each model really lives on its own grid.

% Non-interpolated: same size as the inversion grid
if ~isequal(size(V), size(X))
    warning('MuRAT:matfiles', ['%s %s Hz: the non-interpolated model ' ...
        'is not on the inversion grid.'], prefix, fcName);
end
% Interpolated: same size as the refined grid, different from the original
if ~isequal(size(Vi), size(Xi)) || isequal(size(Vi), size(V))
    warning('MuRAT:matfiles', ['%s %s Hz: the interpolated model ' ...
        'is not on the refined grid.'], prefix, fcName);
end

notInter            =   struct('X', X, 'Y', Y, 'Z', Z);
notInter.(varName)  =   V;
save(fullfile(folder, [prefix '_not_inter_' fcName '_Hz.mat']), ...
    '-struct', 'notInter');

inter                   =   struct('Xi', Xi, 'Yi', Yi, 'Zi', Zi);
inter.(varNameInter)    =   Vi;
save(fullfile(folder, [prefix '_inter_' fcName '_Hz.mat']), ...
    '-struct', 'inter');
end
