function response = calcZenerNetworkImpedance(omega,params)

z = complex(0,0);
for i=1:1:length(params)
    ziInv = complex(0,0);
    for j=1:1:length(params(i).k)
        a = cos(params(i).alpha(j)*pi*0.5);
        b = sin(params(i).alpha(j)*pi*0.5);
        c = (omega.*params(i).tau(j)).^params(i).alpha(j);

        ziInv = ziInv + 1./( c.*(params(i).k(j)*(a + b*complex(0,1))) );
    end
    zi = 1./ziInv;
    z = z + zi;    
end

response.gain=abs(z);
response.phase=angle(z);
response.storage=real(z);
response.loss =imag(z);