function response = calcMaxwellKelvinVoigtNetworkImpedance(omega,paramsIn,...
                            settings)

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


z = complex(0,0);
for i=1:1:length(params)
    ziInv = complex(0,0);
    for j=1:1:size(params(i).abcd,1)

        A = params(i).abcd(j,1);
        B = params(i).abcd(j,2);
        C = params(i).abcd(j,3);
        D = params(i).abcd(j,4);
        if(abs(A)<eps && abs(B)<eps && abs(C)<eps && abs(D)<eps)
            zj = 0;
        elseif(abs(C)<eps && abs(D)<eps)
            zj = (A + (B*complex(0,1)).*omega  );
        elseif(abs(A)<eps && abs(B)<eps)
            zj = 0;    
        else
            zj = (A + (B*complex(0,1)).*omega  ) ...
                ./(C + (D*complex(0,1)).*omega );
        end

        ziInv = ziInv + 1./zj;
    end
    zi = 1./ziInv;
    z = z + zi;    
end
response.frequency=omega;
response.gain   = abs(z);
response.phase  = angle(z);
response.storage= real(z);
response.loss   = imag(z);