function response = calcKelvinVoigtNetworkImpedance(omega,paramsIn,settings)

params = getKelvinVoigtNetworkParameters(paramsIn,settings);

z = complex(0,0);
for i=1:1:length(params)
    ziInv = complex(0,0);
    for j=1:1:length(params(i).k)

        ziInv = ziInv + 1./(params(i).k(j) ...
                         + (params(i).d(j)*complex(0,1)).*omega  );
    end
    zi = 1./ziInv;
    z = z + zi;    
end
response.frequency=omega;
response.gain=abs(z);
response.phase=angle(z);
response.storage=real(z);
response.loss =imag(z);