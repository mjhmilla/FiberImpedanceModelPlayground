function params = getKelvinVoigtNetworkParameters(paramsIn, settings)

if(settings.applyParameterMap==1)

    params = settings.defaultParameters;

    for i=1:1:length(settings.paramMap)
        idxB = settings.paramMap(i).branch;
        idxG = settings.paramMap(i).gainIndex;
        idxP = settings.paramMap(i).phaseIndex;
        idxK = settings.paramMap(i).stiffnessIndex;
        idxD = settings.paramMap(i).dampingIndex;  

        g = paramsIn(idxG);
        p = paramsIn(idxP);
        k = g*cos(p);
        d = g*sin(p);
        params(idxB).k(idxK)=k;
        params(idxB).d(idxD)=d;
    end
    
else
    params=paramsIn;
end