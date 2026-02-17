function errorVec = calcMaxwellKelvinVoigtNetworkModelError(...
                        argsNorm,responseFcn,...
                        expData,settings,flag_plot)

args = argsNorm.*settings.argScale;

params = settings.defaultParameters;

for i=1:1:length(args)
    idxB = settings.paramMap(i).branch;
    row = settings.paramMap(i).abcd(1,1);
    col = settings.paramMap(i).abcd(1,2);
    params(idxB).abcd(row,col) = args(i,1);
end

% n = length(args);
% m = n/2;
% params(1) = struct('k',[],'d',[]);
% 
% g = args(1:m,1);
% p = args((m+1):n,1);
% 
% params(1).k = g.*cos(p);
% params(1).d = g.*sin(p);




response = responseFcn(settings.fittingFrequency,params);


gainExp =interp1(   expData.frequency,...
                    expData.gain,...
                    settings.fittingFrequency);

gainError = response.gain-gainExp;

phaseExp =interp1(  expData.frequency,...
                    expData.phase,...
                    settings.fittingFrequency);

phaseError = response.phase-phaseExp;

errorVec = (gainError.*settings.objScale(1,1) ...
         + phaseError.*settings.objScale(1,2));


if(flag_plot==1)
    figTest=figure;
    subplot(1,2,1);

    plot(expData.frequency,expData.gain,'-','Color',[1,1,1].*0.5);
    hold on;
    plot(settings.fittingFrequency,gainExp,...
         'o','Color',[1,1,1].*0.5,'MarkerFaceColor',[1,1,1].*0.5);
    hold on;
    plot(settings.fittingFrequency,response.gain,'-k');
    hold on;
    box off;
    xlabel('Frequency (rad)');
    ylabel('Gain (N/m)');

    subplot(1,2,2);

    plot(expData.frequency,expData.phase,'-','Color',[1,1,1].*0.5);
    hold on;
    plot(settings.fittingFrequency,phaseExp,...
         'o','Color',[1,1,1].*0.5,'MarkerFaceColor',[1,1,1].*0.5);
    hold on;
    plot(settings.fittingFrequency,response.phase,'-k');
    hold on;
    box off;
    xlabel('Frequency (rad)');
    ylabel('Phase (rad)');    
    
    here=1;
end