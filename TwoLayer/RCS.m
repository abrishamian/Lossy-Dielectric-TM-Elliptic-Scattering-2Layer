       % matlab file for your plot ( remove c and use it in matlab)

clear all
close
load s1.p
load s2.p
plot(s1(:,1),s1(:,2),'linewidth',2);
hold;
plot(s2(:,1),s2(:,2),'r*');
xlabel('\Phi Angle')
ylabel(' \sigma/\lambda')
title('Radar Cross Section of Lossy Dielectric Elliptic Cylinder,TM-Polarization')
axis tight
legend('Series','MoM')
gtext('\phi_0=30^0  f=1[GHz]')
gtext('A_2=\lambda/2   B_2=\lambda/4 U_1=U_2/2')
gtext('\epsilon_{r1}=20  \sigma_1=0.2 [S/m]')
gtext('\epsilon_{r2}=50  \sigma_2=0.5 [S/m]')
pause(5)
print -depsc2 -r300 el2rcs.EPS
print -djpeg -r150 RCS.jpg
close all

