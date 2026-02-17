function params = getMaxwellKelvinVoigtNetworkParameters(paramsIn, settings)

if(settings.applyParameterMap==1)
    params = settings.defaultParameters;
    
    for i=1:1:length(paramsIn)
        idxB = settings.paramMap(i).branch;
        row = settings.paramMap(i).abcd(1,1);
        col = settings.paramMap(i).abcd(1,2);
        params(idxB).abcd(row,col) = paramsIn(i,1);
    end

else
    params=paramsIn;
end