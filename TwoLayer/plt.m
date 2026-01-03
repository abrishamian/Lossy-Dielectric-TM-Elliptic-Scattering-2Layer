close;
clear all
load cx.p
load cy.p
plot(cx(:,1),cx(:,2),'linewidth',2);
hold;
plot(cy(:,1),cy(:,2),'c','linewidth',2);
load sx.p
load sy.p
plot(sx(:,1),sx(:,2),'r*');
plot(sy(:,1),sy(:,2),'k*');
legend('Series : x','Series : y','MoM : x ','MoM : y',2)
title('Distribution of electric filed along X & Y axis, TM-Polarization')
xlabel('Distance [cm]')
ylabel('Electric Field [V/m]')
axis tight
gtext('\phi_0=30^0  f=1[GHz]')
gtext('A_2=\lambda/2   B_2=\lambda/4 U_1=U_2/2')
gtext('\epsilon_{r1}=50  \sigma_1=0.5 [S/m]')
gtext('\epsilon_{r2}=20  \sigma_2=0.2 [S/m]')
pause(6)
print -depsc2 -r300 EL2XY.eps
print -djpeg -r300 ELXY.jpg
close all