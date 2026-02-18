clc;
close all;
clear all;

flag_plotWBT1993=0;


rootDir = getRootProjectDirectory();
addpath(fullfile(rootDir,'src'));

plotDir = fullfile(rootDir,'output');

expName             = '20251118_impedance_larb_1';
%'20251118_impedance_larb_1'
%'20251118_impedance_larb_2';

trialFileName       = 'analysis_larb_08_active_100Lo_20251118';
%'analysis_larb_08_active_100Lo_20251118'
%'analysis_larb_06_active_100Lo_20251118';

jsonFile = fullfile(rootDir,'json',expName,[trialFileName,'.json']);


jsonStr = fileread(jsonFile);

jsonData= jsondecode(jsonStr);

expJsonFile = fullfile(rootDir,'json',expName,[expName,'.json']);
expJsonStr = fileread(expJsonFile);

expJsonData=jsondecode(expJsonStr);

expData.frequency = jsonData(4).segment.H2.frequencyHz * (2*pi);
expData.gain        = jsonData(4).segment.H2.gain;
expData.phase       = jsonData(4).segment.H2.phase;

%%
% Plot Configuration
%%

lineColors = getPaulTolColourSchemes('bright');

numberOfHorizontalPlotColumnsGeneric    = 3;
numberOfVerticalPlotRowsGeneric         = 2;
% 1. Time domain
% 2. gain
% 3. phase
% 4. coherence

plotWidth           = ones(1,numberOfHorizontalPlotColumnsGeneric).*6;
plotHeight          = ones(numberOfVerticalPlotRowsGeneric,1).*6;
plotHorizMarginCm   = 3;
plotVertMarginCm    = 3;
baseFontSize        = 12;

[subPlotPanel, pageWidth,pageHeight]= ...
  plotConfigGeneric(  numberOfHorizontalPlotColumnsGeneric,...
                      numberOfVerticalPlotRowsGeneric,...
                      plotWidth,...
                      plotHeight,...
                      plotHorizMarginCm,...
                      plotVertMarginCm,...
                      baseFontSize); 
%%
%
% Basic parameters
%
%%
mm2m=(0.001);

omegaMax = 90;
omegaHz = [0:0.01:1]' .* omegaMax;
omega = omegaHz .* (2*pi);

area_mm2 = (pi/4)*expJsonData.experiment.width_mm ...
                 *expJsonData.experiment.height_mm;
area_m2 = area_mm2 * (mm2m*mm2m);

length_mm = expJsonData.experiment.length_mm;
length_m  = length_mm*mm2m;

%%
% New model to test:
%
%                      k2
%                   |-/\/\/-|
% |--[----/\/\/-----|       |--
%    d1     k1      |---[---|
%                      d2
%  
% d1: represents the cross-bridge-actin bond.
% k2 & d2: represents the impedance of the attached cross-bridges
%%
M2026(1).abcd = [0,1,1,1;...
                 1,0.1,0,0];

paramMapM2026(3) = struct('branch',[],'abcd',[]);

paramMapM2026(1).branch   = 1;
paramMapM2026(1).abcd     = [1,2]; 
paramMapM2026(2).branch   = 1;
paramMapM2026(2).abcd     = [2,1]; 
paramMapM2026(3).branch   = 1;
paramMapM2026(3).abcd     = [2,2];

fitVecM2026 = zeros(length(paramMapM2026),1);
for i=1:1:length(paramMapM2026)
    idxB = paramMapM2026(i).branch;
    row  = paramMapM2026(i).abcd(1,1);
    col  = paramMapM2026(i).abcd(1,2);
    fitVecM2026(i,1) = M2026(idxB).abcd(row,col);
end

settingsFitM2026.fittingFrequency     = expData.frequency;
settingsFitM2026.objScale             = [1/max(jsonData(4).segment.H2.gain),...
                                         1/max(jsonData(4).segment.H2.phase)];
settingsFitM2026.argScale             = ones(size(fitVecM2026));

settingsM2026.paramMap            = paramMapM2026;
settingsM2026.defaultParameters   = M2026;
settingsM2026.applyParameterMap   = 1;

responseM2026Fcn = ...
    @(arg1,arg2)calcMaxwellKelvinVoigtNetworkImpedance(arg1,arg2,settingsM2026);

errorVec2026S = calcImpedanceModelError( fitVecM2026,responseM2026Fcn,...
                                    expData,settingsFitM2026,0);

errorM2026Fcn = @(arg)calcImpedanceModelError(arg,...
                    responseM2026Fcn,expData,settingsFitM2026,0);

fitVecM2026Norm = fitVecM2026 ./ settingsFitM2026.argScale;
options = optimset('MaxFunEvals',1e4,'MaxIter',1e4);
[x,resnorm,residual,exitflag] = ...
    lsqnonlin(errorM2026Fcn,fitVecM2026Norm,zeros(size(fitVecM2026Norm)),[],options);


M2026FitResponse = responseM2026Fcn(settingsFitM2026.fittingFrequency,x);

errorVecF2026 = calcImpedanceModelError( x,responseM2026Fcn,...
                                    expData,settingsFitM2026,0);


%%
% Kawai M, Brandt PW. Sinusoidal analysis: a high resolution method for 
% correlating biochemical reactions with physiological processes in 
% activated skeletal muscles of rabbit, frog and crayfish. Journal of 
% Muscle Research & Cell Motility. 1980 Sep;1(3):279-303.
%%
% Here
% Z(s) = (P1 + P2 s)/(P3 + P4s)
%
% Note that this notation differs from Kawai & Brandt. Also note that
% Kawai and Brandt did publish a,b,c but not A,B,C
%
KB1980(4) = struct('abcd',[]);



%H
KB1980(1).abcd = [1,0,        0, 0];
KB1980(2).abcd = [0,1,0.87*2*pi, 1];
KB1980(3).abcd = [0,1,21.9*2*pi, 1];
KB1980(4).abcd = [0,1,83.8*2*pi, 1];

paramMapMKV(7) = struct('branch',[],'abcd',[]);

paramMapMKV(1).branch = 1;
paramMapMKV(1).abcd=[1,1];

paramMapMKV(2).branch = 2;
paramMapMKV(2).abcd=[1,2];

paramMapMKV(3).branch = 2;
paramMapMKV(3).abcd=[1,3];

paramMapMKV(4).branch = 3;
paramMapMKV(4).abcd=[1,2];

paramMapMKV(5).branch = 3;
paramMapMKV(5).abcd=[1,3];

paramMapMKV(6).branch = 4;
paramMapMKV(6).abcd=[1,2];

paramMapMKV(7).branch = 4;
paramMapMKV(7).abcd=[1,3];

fitVecMKV0 = zeros(length(paramMapMKV),1);
for i=1:1:length(paramMapMKV)
    idxB = paramMapMKV(i).branch;
    row = paramMapMKV(i).abcd(1,1);
    col = paramMapMKV(i).abcd(1,2);
    fitVecMKV0(i,1) = KB1980(idxB).abcd(row,col);
end


settingsFitMKV.fittingFrequency     = expData.frequency;
settingsFitMKV.objScale             = [1/max(jsonData(4).segment.H2.gain),...
                                       1/max(jsonData(4).segment.H2.phase)];
settingsFitMKV.argScale             = ones(size(fitVecMKV0));

settingsMKV.paramMap            = paramMapMKV;
settingsMKV.defaultParameters   = KB1980;
settingsMKV.applyParameterMap   = 1;

responseMKVFcn = ...
    @(arg1,arg2)calcMaxwellKelvinVoigtNetworkImpedance(arg1,arg2,settingsMKV);

errorVecS = calcImpedanceModelError( fitVecMKV0,responseMKVFcn,...
                                    expData,settingsFitMKV,0);

errorMKVFcn = @(arg)calcImpedanceModelError(arg,...
                    responseMKVFcn,expData,settingsFitMKV,0);

fitVecMKVNorm = fitVecMKV0 ./ settingsFitMKV.argScale;
options = optimset('MaxFunEvals',1e4,'MaxIter',1e4);
[x,resnorm,residual,exitflag] = ...
    lsqnonlin(errorMKVFcn,fitVecMKVNorm,zeros(size(fitVecMKVNorm)),[],options);


KB1980FitResponse = responseMKVFcn(settingsFitMKV.fittingFrequency,x);

errorVecF = calcImpedanceModelError( x,responseMKVFcn,...
                                    expData,settingsFitMKV,0);

%%
% De Winkel ME, Blangé T, Treijtel BW. The complex Young's modulus of 
% skeletal muscle fibre segments in the high frequency range determined 
% from tension transients. Journal of Muscle Research & Cell Motility. 
% 1993 Jun;14(3):302-10.
%%

WBT1993(3) = struct('E',[],'mu',[],'tau',[],'name','');

WBT1993(1).name = 'WBT1993: relax-7';
WBT1993(1).E_Nm2   = [  2.64;    1.61;   0.42; 0.16].*(1e7);
WBT1993(1).mu_Nsm2 = [     0;  1.43e2;  0.57e3; 2.79e4];
WBT1993(1).tau_s   = [     0;    2.98;  4.08e1; 0.68e3].*(1e-6);
n=(1/3);
WBT1993(1).color = lineColors.cyan.*n + lineColors.blue.*(1-n);

% I have no idea how tau was calculated. It is not the time-constant
% of each Kelvin-Voigt element (mu/E). 

WBT1993(2).name = 'WBT1993: rigor-5';
WBT1993(2).E_Nm2   = [  5.55;    4.16;   1.86].*(1e7);
WBT1993(2).mu_Nsm2 = [     0;     7e2;   1.28e4];
WBT1993(2).tau_s   = [     0;    7.07;   0.31e3].*(1e-6);
n=(2/3);
WBT1993(2).color = lineColors.cyan.*n + lineColors.blue.*(1-n);

WBT1993(3).name = 'WBT1993: rigor-7';
WBT1993(3).E_Nm2   = [    6.41;    6.25;   3.57  ;   1.65].*(1e7);
WBT1993(3).mu_Nsm2 = [       0;  4.91e2;  5.24e3;   3.80e4];
WBT1993(3).tau_s   = [       0;    3.77;   7.74e1;  1.18e3].*(1e-6);
n=1;
WBT1993(3).color = lineColors.cyan.*n + lineColors.blue.*(1-n);


k0 = WBT1993(1).E_Nm2.*(area_m2/length_m);
d0 = WBT1993(1).mu_Nsm2.*(area_m2/length_m);
g0 = sqrt(k0.^2 + d0.^2);
p0 = atan2(d0,k0);

paramsKV(1)=struct('k',[],'d',[]);
paramsKV(1).k=k0;
paramsKV(1).d=d0;

assert(length(k0)==length(d0),...
       'Error: stiffness and damping lengths mismatch');

paramMapKV(4) = struct('branch',[],...
                        'gainIndex',[],'phaseIndex',[],...
                        'stiffnessIndex',[],'dampingIndex',[]);

paramMapKV(1).branch        = 1;
paramMapKV(1).gainIndex     = 1;
paramMapKV(1).phaseIndex    = length(k0)+1;
paramMapKV(1).stiffnessIndex= 1;
paramMapKV(1).dampingIndex  = 1;

paramMapKV(2).branch        = 1;
paramMapKV(2).gainIndex     = 2;
paramMapKV(2).phaseIndex    = length(k0)+2;
paramMapKV(2).stiffnessIndex= 2;
paramMapKV(2).dampingIndex  = 2;

paramMapKV(3).branch        = 1;
paramMapKV(3).gainIndex     = 3;
paramMapKV(3).phaseIndex    = length(k0)+3;
paramMapKV(3).stiffnessIndex= 3;
paramMapKV(3).dampingIndex  = 3;

paramMapKV(4).branch        = 1;
paramMapKV(4).gainIndex     = 4;
paramMapKV(4).phaseIndex    = length(k0)+4;
paramMapKV(4).stiffnessIndex= 4;
paramMapKV(4).dampingIndex  = 4;

fitVecKV0 = zeros(length(paramMapKV)*2,1);

for i=1:1:length(paramMapKV)
    idxB = paramMapKV(i).branch;
    idxG = paramMapKV(i).gainIndex;
    idxP = paramMapKV(i).phaseIndex;
    idxK = paramMapKV(i).stiffnessIndex;
    idxD = paramMapKV(i).dampingIndex;

    k = paramsKV(idxB).k(idxK);
    d = paramsKV(idxB).d(idxD);
    g = sqrt(k^2+d^2);
    p=atan2(d,k);
    fitVecKV0(idxG)=g;
    fitVecKV0(idxP)=p;    
end


settingsFitKV.fittingFrequency   = expData.frequency;
settingsFitKV.objScale           = [1/max(jsonData(4).segment.H2.gain),...
                                    1/max(jsonData(4).segment.H2.phase)];

settingsKV.paramMap            = paramMapKV;
settingsKV.defaultParameters   = paramsKV;
settingsKV.applyParameterMap   = 1;


fitVecKVNorm    = fitVecKV0;
responseKVFcn   =...
    @(arg1,arg2)calcKelvinVoigtNetworkImpedance(arg1,arg2, settingsKV);

settingsFitKV.argScale = ones(size(fitVecKV0));


errorFit   = calcImpedanceModelError(fitVecKVNorm,...
                responseKVFcn,expData,settingsFitKV,0);

errorFcn = @(arg)calcImpedanceModelError(arg,responseKVFcn,...
                    expData,settingsFitKV,0);

options = optimset('MaxFunEvals',1e4,'MaxIter',1e3);
[x,resnorm,residual,exitflag] = ...
    lsqnonlin(errorFcn,fitVecKVNorm,zeros(size(fitVecKVNorm)),[],options);

WBT1993Fit = getKelvinVoigtNetworkParameters(x,settingsKV);

WBT1993FitResponse= calcKelvinVoigtNetworkImpedance(...
                        settingsFitKV.fittingFrequency,x,settingsKV);
here=1;


figH=figure;


figure(figH);
subplot('Position',reshape(subPlotPanel(1,1,:),1,4));

    plot(jsonData(4).segment.H2.frequencyHz,...
         jsonData(4).segment.H2.gain,'-','Color',[1,1,1].*0.5,...
         'DisplayName','Exp','LineWidth',1);
    hold on;    

    plot(   WBT1993FitResponse.frequency./(2*pi),...
            WBT1993FitResponse.gain,...
            '-','Color',lineColors.red,...
            'DisplayName','WBT1993-fit');            
    hold on;
    plot(   KB1980FitResponse.frequency./(2*pi),...
            KB1980FitResponse.gain,...
            '-','Color',lineColors.purple,...
            'DisplayName','KB1980-fit');   
    hold on;
    plot(   M2026FitResponse.frequency./(2*pi),...
            M2026FitResponse.gain,...
            '-','Color',lineColors.cyan,...
            'DisplayName','Model');        
    hold on;
    h=legend('Location','best','NumColumns',2);
    lPos = h.Position;
    h.Position(1)=0.;
    h.Position(2)=0;
    legend box off;        

    xlabel('Frequency (Hz)');
    ylabel('Gain N/m');
    title('A.');

    box off;

subplot('Position',reshape(subPlotPanel(1,2,:),1,4));
    plot(jsonData(4).segment.H2.frequencyHz,...
         jsonData(4).segment.H2.phase.*(180/pi),...
         '-','Color',[1,1,1].*0.5,'LineWidth',1);
    hold on;    
    plot(   WBT1993FitResponse.frequency./(2*pi),...
            WBT1993FitResponse.phase.*(180/pi),...
            '-','Color',lineColors.red,...
            'DisplayName','WBT1993-fit');            
    hold on;
    plot(   KB1980FitResponse.frequency./(2*pi),...
            KB1980FitResponse.phase.*(180/pi),...
            '-','Color',lineColors.purple,...
            'DisplayName','KB1980-fit');            
    hold on;
    plot(   M2026FitResponse.frequency./(2*pi),...
            M2026FitResponse.phase.*(180/pi),...
            '-','Color',lineColors.cyan,...
            'DisplayName','Model');        
    hold on;
    xlabel('Frequency (Hz)');
    ylabel('Phase (degrees)');
    title('B.');
    
    box off;

subplot('Position',reshape(subPlotPanel(1,3,:),1,4));
    plot(jsonData(4).segment.H2.frequencyHz,...
         jsonData(4).segment.H2.coherenceSq,...
         '-','Color',[1,1,1].*0.5,'LineWidth',1);
    hold on;    
    box off;

    xlabel('Frequency (Hz)');
    ylabel('Coherence Squared ($$\phi^2$$)');
    title('C.');
    
    box off;    
    

subplot('Position',reshape(subPlotPanel(2,1,:),1,4));
    plot(jsonData(4).segment.H2.frequencyHz,...
         jsonData(4).segment.H2.gain.*cos(jsonData(4).segment.H2.phase),...
         '-','Color',[1,1,1].*0.5,'LineWidth',1);
    hold on;
    plot(WBT1993FitResponse.frequency./(2*pi),...
         WBT1993FitResponse.storage,...
        '-','Color',lineColors.red,...
        'DisplayName','WBT1993-fit');            
    hold on;
    plot(   KB1980FitResponse.frequency./(2*pi),...
            KB1980FitResponse.storage,...
            '-','Color',lineColors.purple,...
            'DisplayName','KB1980-fit');            
    hold on;
    plot(   M2026FitResponse.frequency./(2*pi),...
            M2026FitResponse.storage,...
            '-','Color',lineColors.cyan,...
            'DisplayName','Model');        
    hold on;
    xlabel('Frequency (Hz)');
    ylabel('Storage Modulus N/m');
    title('D.');
    box off;

subplot('Position',reshape(subPlotPanel(2,2,:),1,4));
    plot(jsonData(4).segment.H2.frequencyHz,...
         jsonData(4).segment.H2.gain.*sin(jsonData(4).segment.H2.phase),...
         '-','Color',[1,1,1].*0.5,'LineWidth',1);
    hold on;
    plot(WBT1993FitResponse.frequency./(2*pi),...
         WBT1993FitResponse.loss,...
     '-','Color',lineColors.red,'DisplayName','WBT1993-fit');            
    hold on;
    plot(KB1980FitResponse.frequency./(2*pi),...
         KB1980FitResponse.loss,...
         '-','Color',lineColors.purple,'DisplayName','KB1980-fit');            
    hold on;
    plot(   M2026FitResponse.frequency./(2*pi),...
            M2026FitResponse.loss,...
            '-','Color',lineColors.cyan,...
            'DisplayName','Model');        
    hold on;

    xlabel('Frequency (Hz)');
    ylabel('Loss Modulus Ns/m');
    title('E.');
    box off;

subplot('Position',reshape(subPlotPanel(2,3,:),1,4));
    plot(jsonData(4).segment.H2.gain.*cos(jsonData(4).segment.H2.phase),...
         jsonData(4).segment.H2.gain.*sin(jsonData(4).segment.H2.phase),...
         '-','Color',[1,1,1].*0.5,'LineWidth',1);
    hold on;
    plot(WBT1993FitResponse.storage,...
         WBT1993FitResponse.loss,...
     '-','Color',lineColors.red,'DisplayName','WBT1993-fit');            
    hold on;
    plot(KB1980FitResponse.storage,...
         KB1980FitResponse.loss,...
         '-','Color',lineColors.purple,'DisplayName','KB1980-fit');            
    hold on;
    plot(   M2026FitResponse.storage,...
            M2026FitResponse.loss,...
            '-','Color',lineColors.cyan,...
            'DisplayName','Model');        
    hold on; 
   
    xlabel('Storage N/m');
    ylabel('Loss Modulus Ns/m');
    title('F.');
    box off; 


if(flag_plotWBT1993==1)
    for i = 1:1:length(WBT1993)
    
        paramsKV(1) = struct('k',[],'d',[]);
    
        paramsKV(1).k=zeros(size(WBT1993(i).E_Nm2));
        paramsKV(1).d=zeros(size(WBT1993(i).E_Nm2));
    
    
        for j=1:1:length(WBT1993(i).E_Nm2)
            paramsKV(1).k(j) = WBT1993(i).E_Nm2(j)*(area_m2/length_m);
            paramsKV(1).d(j) = WBT1993(i).mu_Nsm2(j)*(area_m2/length_m);
        end
    
    
        settingsKV.applyParameterMap=0;
        responseKV = calcKelvinVoigtNetworkImpedance(omega,paramsKV,settingsKV);
    
        figure(figH);
        subplot('Position',reshape(subPlotPanel(1,1,:),1,4));
            plot(omegaHz,responseKV.gain,'-','Color',WBT1993(i).color,...
                 'DisplayName',WBT1993(i).name);
            hold on;

        
        subplot('Position',reshape(subPlotPanel(1,2,:),1,4));
            plot(jsonData(4).segment.H2.frequencyHz,...
                 jsonData(4).segment.H2.phase.*(180/pi),...
                 '-','Color',[1,1,1].*0.5,'LineWidth',1);
            hold on;    
            plot(omegaHz,responseKV.phase.*(180/pi),...
                '-','Color',WBT1993(i).color);
            hold on;    

%     
%         subplot('Position',reshape(subPlotPanel(1,3,:),1,4));
%     
%             loglog(paramsKV(1).k(:),...
%                    paramsKV(1).d(:),...
%                 '-','Color',WBT1993(i).color,...
%                 'MarkerFaceColor',WBT1993(i).color);
%             hold on;            
%             loglog(paramsKV(1).k(:),...
%                paramsKV(1).d(:),...
%             'o','Color',WBT1993(i).color,...
%             'MarkerFaceColor',WBT1993(i).color);
%             hold on;  
%     
%             if(i==length(WBT1993))
%                 loglog(WBT1993Fit(1).k(:),...
%                        WBT1993Fit(1).d(:),...
%                     '-','Color',lineColors.red,...
%                     'MarkerFaceColor',lineColors.red);
%                 hold on;            
%                 loglog(WBT1993Fit(1).k(:),...
%                    WBT1993Fit(1).d(:),...
%                 'o','Color',lineColors.red,...
%                 'MarkerFaceColor',lineColors.red);
%                 hold on;  
%             end
%     
%             xlabel('Stiffness log(N/m)');
%             ylabel('Damping log(Ns/m');
%             title('C.');
%             
%             box off;        
        
        subplot('Position',reshape(subPlotPanel(2,1,:),1,4));
            plot(omegaHz,responseKV.storage,...
                '-','Color',WBT1993(i).color);
            hold on;

    
        subplot('Position',reshape(subPlotPanel(2,2,:),1,4));

            plot(omegaHz,responseKV.loss,...
                '-','Color',WBT1993(i).color);
    end
end


figH=configPlotExporter(figH, ...
                pageWidth, pageHeight);
fileName =    ['fig_ImpedanceModels_',trialFileName];
print('-dpdf', fullfile(plotDir,[fileName,'.pdf']));    
saveas(figH,fullfile(plotDir,[fileName,'.fig']));



