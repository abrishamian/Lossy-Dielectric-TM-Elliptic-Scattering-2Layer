close;
clear all
load cx.p
load cy.p
plot(cx(:,1),cx(:,2));
hold;
plot(cy(:,1),cy(:,2),'r');
load sx.p
load sy.p
plot(sx(:,1),sx(:,2),'*');
plot(sy(:,1),sy(:,2),'ro');
legend('Series : x','Series : y','MoM : x ','MoM : y')
title('Distribution of electric filed along X & Y axis, TM-Polarization')
xlabel('Distance [cm]')
ylabel('Electric Field [V/m]')
axis tight
gtext('\phi_0=30^0  f=1[GHz]')
gtext('A_2=\lambda   B_2=\lambda/2 U_1=U_2/2')
gtext('\epsilon_{r1}=5  \sigma_1=0.05 [S/m]')
gtext('\epsilon_{r2}=2  \sigma_2=0.02 [S/m]')
pause
print -deps2 -r300 ELXY.eps
print -djpeg -r300 ELXY.jpg
