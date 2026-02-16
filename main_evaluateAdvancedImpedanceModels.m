clc;
close all;
clear all;

mm2m=(0.001);

rootDir = getRootProjectDirectory();
addpath(fullfile(rootDir,'src'));

plotDir = fullfile(rootDir,'output');

jsonFile = fullfile(rootDir,'json','20251118_impedance_larb_1',...
                    'analysis_larb_08_active_100Lo_20251118.json');

jsonStr = fileread(jsonFile);

jsonData= jsondecode(jsonStr);

expJsonFile = fullfile(rootDir,'json','20251118_impedance_larb_1',...
                                '20251118_impedance_larb_1.json');
expJsonStr = fileread(expJsonFile);

expJsonData=jsondecode(expJsonStr);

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

omegaMax = 90;
omegaHz = [0:0.01:1]' .* omegaMax;
omega = omegaHz .* (2*pi);

area_mm2 = (pi/4)*expJsonData.experiment.width_mm ...
                 *expJsonData.experiment.height_mm;
area_m2 = area_mm2 * (mm2m*mm2m);

length_mm = expJsonData.experiment.length_mm;
length_m  = length_mm*mm2m;


k0 = WBT1993(1).E_Nm2.*(area_m2/length_m);
d0 = WBT1993(1).mu_Nsm2.*(area_m2/length_m);
g0 = sqrt(k0.^2 + d0.^2);
p0 = atan2(d0,k0);

params0 = [g0;p0];

expData.frequency = jsonData(4).segment.H2.frequencyHz * (2*pi);
expData.gain        = jsonData(4).segment.H2.gain;
expData.phase       = jsonData(4).segment.H2.phase;

settings.model              = 'NComponentKelvinVoigtModel';
settings.fittingFrequency   = expData.frequency;
settings.objScale  = [2/max(jsonData(4).segment.H2.gain),...
                      1/max(jsonData(4).segment.H2.phase)];
settings.lambda = 1;


paramsNorm = params0;
settings.argScale = ones(size(params0));
errorFit   = calcImpedanceModelError(paramsNorm,expData,settings,0);

errorFcn = @(arg)calcImpedanceModelError(arg,expData,settings,0);


options = optimset('MaxFunEvals',1e4,'MaxIter',1e3);
[x,resnorm,residual,exitflag] = ...
    lsqnonlin(errorFcn,paramsNorm,zeros(size(paramsNorm)),[],options);

paramsNorm = settings.argScale.*x;    
    

errorFit=calcImpedanceModelError(paramsNorm,expData,settings,1);
here=1;





figH=figure;

for i = 1:1:length(WBT1993)

    paramsNKV(1) = struct('k',[],'d',[]);

    paramsNKV(1).k=zeros(size(WBT1993(i).E_Nm2));
    paramsNKV(1).d=zeros(size(WBT1993(i).E_Nm2));


    for j=1:1:length(WBT1993(i).E_Nm2)
        paramsNKV(1).k(j) = WBT1993(i).E_Nm2(j)*(area_m2/length_m);
        paramsNKV(1).d(j) = WBT1993(i).mu_Nsm2(j)*(area_m2/length_m);
    end

    responseNKV = calcNComponentKelvinVoigtModel(omega,paramsNKV);    

    figure(figH);
    subplot('Position',reshape(subPlotPanel(1,1,:),1,4));
        if(i==1)
            plot(jsonData(4).segment.H2.frequencyHz,...
                 jsonData(4).segment.H2.gain,'-','Color',[1,1,1].*0.5,...
                 'DisplayName','Exp','LineWidth',1);
            hold on;    
        end
        plot(omegaHz,responseNKV.gain,'-','Color',WBT1993(i).color,...
             'DisplayName',WBT1993(i).name);
        hold on;
        if(i==length(WBT1993))
            h=legend('Location','best','NumColumns',2);
            lPos = h.Position;
            h.Position(1)=0.;
            h.Position(2)=0;
            legend box off;        
        end
        if(i==1)
            xlabel('Frequency (Hz)');
            ylabel('Gain N/m');
            title('A.');
        end
        box off;
    
    subplot('Position',reshape(subPlotPanel(1,2,:),1,4));
        plot(jsonData(4).segment.H2.frequencyHz,...
             jsonData(4).segment.H2.phase.*(180/pi),...
             '-','Color',[1,1,1].*0.5,'LineWidth',1);
        hold on;    
        plot(omegaHz,responseNKV.phase.*(180/pi),...
            '-','Color',WBT1993(i).color);
        hold on;    

        xlabel('Frequency (Hz)');
        ylabel('Phase (degrees)');
        title('B.');
        
        box off;

    subplot('Position',reshape(subPlotPanel(1,3,:),1,4));

        for j=1:1:length(WBT1993(i).E_Nm2)
            loglog(paramsNKV(1).k(j),...
                   paramsNKV(1).d(j),...
                'o','Color',WBT1993(i).color,...
                'MarkerFaceColor',WBT1993(i).color);
            hold on;             
        end

        xlabel('Stiffness log(N/m)');
        ylabel('Damping log(Ns/m');
        title('C.');
        
        box off;        
    
    subplot('Position',reshape(subPlotPanel(2,1,:),1,4));
        plot(omegaHz,responseNKV.storage,...
            '-','Color',WBT1993(i).color);
        hold on;
        xlabel('Frequency (Hz)');
        ylabel('Storage Modulus N/m');
        title('C.');
        box off;

    subplot('Position',reshape(subPlotPanel(2,2,:),1,4));
        plot(omegaHz,responseNKV.loss,...
            '-','Color',WBT1993(i).color);
        hold on;
        xlabel('Frequency (Hz)');
        ylabel('Loss Modulus N/m');
        title('D.');
        box off;

    subplot('Position',reshape(subPlotPanel(2,3,:),1,4));
        plot(omegaHz,atan2(responseNKV.loss,...
                           responseNKV.storage).*(180/pi),...
            '-','Color',WBT1993(i).color);
        hold on;    
        xlabel('Frequency (Hz)');
        ylabel('$$\delta$$');
        title('E.');
        box off;    
end


figH=configPlotExporter(figH, ...
                pageWidth, pageHeight);
fileName =    ['fig_ImpedanceModels'];
print('-dpdf', fullfile(plotDir,[fileName,'.pdf']));    
saveas(figH,fullfile(plotDir,[fileName,'.fig']));



