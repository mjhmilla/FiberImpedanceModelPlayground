function response = calcThreeComponentZenerModel(omega,params)

alpha=params.alpha;
tau=params.tau;
E1=params.E1;
E2=params.E2;
E3=params.E3;

a = cos(alpha*pi*0.5);
b = sin(alpha*pi*0.5);
c = (omega.*tau).^alpha;


sigmaDenom = (E3^2*b^2+E3^2*a^2).*(c.^2)...
             +(2*E2*E3*a).*c+E2^2;

sigmaNumReal = ...
    ((E2+E1)*E3^2*b^2 ...
    +(E2+E1)*E3^2*a^2).*c.^2 ... 
    +((E2^2+2*E1*E2)*E3*a).*c...
     +E1*E2^2;

sigmaNumImag = (E2^2*E3*b).*c;

gain = sqrt((sigmaNumReal./sigmaDenom).^2 ...
           +(sigmaNumImag./sigmaDenom).^2);

phase = atan2((sigmaNumImag./sigmaDenom),...
              (sigmaNumReal./sigmaDenom));
%
% Lets try this numerically
%
zA = E1.*complex(1,0);
zInvB = (1./E2*complex(1,0))...
       +(1./( ((omega.*tau).^(alpha)).*(E3.*(a + b.*complex(0,1))) ));
zB = 1./zInvB;
z = zA+zB;

gainZ = abs(z);
phaseZ= angle(z);


response.gain=gain;
response.phase=phase;
response.storage=(sigmaNumReal./sigmaDenom);
response.loss =(sigmaNumImag./sigmaDenom);