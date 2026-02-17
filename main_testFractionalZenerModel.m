clc;
close all;
clear all;




rootDir = getRootProjectDirectory();
addpath(fullfile(rootDir,'src'));



%
% 3 component model - symbolic, hand coded
%


params3.alpha=0.5;
params3.tau = 0.01;
params3.E1 = 1;
params3.E2 = 10;
params3.E3 = 10;

omegaMax = 100;
omegaHz = [0:0.01:1]' .* omegaMax;
omega = omegaHz .* (2*pi);

response3 = calcThreeComponentZenerModel(omega,params3);

%
% 3 component model - hand coded, numerical
%

paramsN3(2) = struct('k',[],'alpha',[],'tau',[]);
% Each struct index is a parallel branch
% Each element in E, alpha, and tau, is a series connection of a Zener
% element

paramsN3(1).k        = [params3.E1];
paramsN3(1).alpha    = [0];
paramsN3(1).tau      = [0];

paramsN3(2).k        = [params3.E2;params3.E3];
paramsN3(2).alpha    = [         0;params3.alpha];
paramsN3(2).tau      = [         0;params3.tau];

responseN3 = calcZenerNetworkImpedance(omega,paramsN3);

figH=figure;
subplot(2,3,1);      
    plot(omegaHz,response3.gain,'-k','LineWidth',2);
    hold on;
    plot(omegaHz,responseN3.gain,'-m');
    hold on;
    xlabel('Frequency (Hz)');
    ylabel('Gain N/m');
    box off;

subplot(2,3,2); 
    plot(omegaHz,response3.phase.*(180/pi),'-k','LineWidth',2);
    hold on;
    plot(omegaHz,responseN3.phase.*(180/pi),'-m');
    
    xlabel('Frequency (Hz)');
    ylabel('Phase (degrees)');
    box off;
    title('Three Component Fractional Zener model');

subplot(2,3,4);
    plot(omegaHz,response3.storage,'-k','LineWidth',2);
    hold on;
    plot(omegaHz,responseN3.storage,'-m');    
    xlabel('Frequency (Hz)');
    ylabel('Storage Modulus N/m');
    box off;
subplot(2,3,5);
    plot(omegaHz,response3.loss,'-k','LineWidth',2);
    hold on;
    plot(omegaHz,responseN3.loss,'-m');
    xlabel('Frequency (Hz)');
    ylabel('Loss Modulus N/m');
    box off;
subplot(2,3,6);
    plot(omegaHz,atan2(response3.loss,response3.storage).*(180/pi),...
        '-k','LineWidth',2);
    hold on;
    plot(omegaHz,atan2(responseN3.loss,responseN3.storage).*(180/pi),'-m');    
    xlabel('Frequency (Hz)');
    ylabel('$$\delta$$');
    box off;
