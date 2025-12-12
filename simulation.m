clc;
tic
close all;
clear all;
r=1;          % Ratio of Gaussian beam waist to incident-pupil radius
%%
% Refractive index is assumed to be n=1; wavelength is normalised to 1.
k=2*pi;                % Wave number
NA=0.01;                % Numerical aperture setting
sita=asin(NA);
%%
% Incident polarisation state
deta0=pi/2;            % Initial polarisation angle of incident light
A=1;
m=32;                  % Topological charge of incident VVB
%%
% Image-plane grid size (field of view).  nx=100 for NA=0.1, nx=1000 for NA=0.01;
% smaller nx speeds up calculation—adjust according to your needs.
nx=1000;                % Grid number (lower -> faster)
x=linspace(-1000,1000,nx);    % Lateral range in units of wavelength (FOV setting)
ny=1000;                % Grid number (lower -> faster)
y=linspace(-1000,1000,ny);    % Lateral range in units of wavelength (FOV setting)
z=0.0;                 % Axial position in units of wavelength; z=0 is the geometrical focal plane
%%
% Initialise field arrays
E=zeros(ny,nx);
Ex=zeros(ny,nx);
Ey=zeros(ny,nx);
Ez=zeros(ny,nx);

Ei=zeros(ny,nx);
Ej=zeros(ny,nx);
Ek=zeros(ny,nx);

Eiy=zeros(ny,nx);
Ejy=zeros(ny,nx);
Eky=zeros(ny,nx);

Ix=zeros(ny,nx);
Iy=zeros(ny,nx);
Iz=zeros(ny,nx);
It=zeros(ny,nx);
%%
% Parallel loop
parfor ii=1:nx
    ii
    for kk=1:ny
        E(kk,ii)=0;
        Ei(kk,ii)=0;
        Ej(kk,ii)=0;
        Ek(kk,ii)=0;
        Eiy(kk,ii)=0;
        Ejy(kk,ii)=0;
        Eky(kk,ii)=0;
%%
% Segmented summation代替double-integral (see Supplement Eq.(1)); full integral too slow in MATLAB
        dFai=0.01;          % Angular step accuracy
        for Fai=0:dFai:2*pi
            xita=linspace(0.0.*sita,sita,100);
            dxita=xita(2)-xita(1);        % theta in the paper
            % Polar coordinates in image plane: p=radial distance, daF=azimuth
            p=sqrt(x(ii).^2+y(kk).^2);
            daF=atan2(y(kk),x(ii));
%%
% Incident polarisation components
            VVB_x=cos(m.*Fai+deta0).^A;
            VVB_y=sin(m.*Fai+deta0).^A;
% ---------- light-pen sampling points (start) ----------
sk1=0;   fai00a1=0;   sk2=100;  fai00a2=0;   sk3=200;  fai00a3=0;   sk4=300;  fai00a4=0;
sk5=100; fai00a5=pi;  sk6=200;  fai00a6=pi;  sk7=300;  fai00a7=pi;           % horizontal bars of “8”
% frame of “8”
sk8=316;  fai00a8=-18.4*pi/180;   sk9=316;  fai00a9=-161.6*pi/180;
sk10=316; fai00a10=18.4*pi/180;   sk11=316; fai00a11=161.6*pi/180;
sk12=361; fai00a12=-33.7*pi/180;  sk13=361; fai00a13=-146.3*pi/180;
sk14=361; fai00a14=33.7*pi/180;   sk15=361; fai00a15=146.3*pi/180;
sk16=424; fai00a16=-45*pi/180;    sk17=424; fai00a17=-135*pi/180;
sk18=424; fai00a18=45*pi/180;     sk19=424; fai00a19=135*pi/180;
sk20=500; fai00a20=-53.1*pi/180;  sk21=500; fai00a21=-126.9*pi/180;
sk22=500; fai00a22=53.1*pi/180;   sk23=500; fai00a23=126.9*pi/180;
sk24=583; fai00a24=-59*pi/180;    sk25=583; fai00a25=-121*pi/180;
sk26=583; fai00a26=59*pi/180;     sk27=583; fai00a27=121*pi/180;
sk28=671; fai00a28=-63.4*pi/180;  sk29=671; fai00a29=-116.6*pi/180;
sk30=671; fai00a30=63.4*pi/180;   sk31=671; fai00a31=116.6*pi/180;
% upper & lower bars of “8”
sk32=632; fai00a32=-71.6*pi/180;  sk33=632; fai00a33=-108.4*pi/180;
sk34=632; fai00a34=71.6*pi/180;   sk35=632; fai00a35=108.4*pi/180;
sk36=608; fai00a36=-80.5*pi/180;  sk37=608; fai00a37=-99.5*pi/180;
sk38=608; fai00a38=80.5*pi/180;   sk39=608; fai00a39=99.5*pi/180;
sk40=600; fai00a40=-pi/2;         sk41=600; fai00a41=pi/2;



% ---------- light-pen sampling points (end) ----------
% Complex amplitude of the “light pen” (see Supplement Eq.(2));
% sj=1.25, zj=0; xj,yj controlled by 1st exp; 2nd exp gives polarisation & OAM
Pa=1.25.*exp(sk1.*1i.*k.*sin(xita).*cos(Fai+fai00a1)).*cos(31.*Fai)+...
   1.25.*exp(sk2.*1i.*k.*sin(xita).*cos(Fai+fai00a2)).*cos(31.*Fai)+...
   1.25.*exp(sk3.*1i.*k.*sin(xita).*cos(Fai+fai00a3)).*cos(31.*Fai)+...
   exp(sk4.*1i.*k.*sin(xita).*cos(Fai+fai00a4)).*exp(1i.*31.*Fai)+...
   1.25.*exp(sk5.*1i.*k.*sin(xita).*cos(Fai+fai00a5)).*cos(31.*Fai)+...
   1.25.*exp(sk6.*1i.*k.*sin(xita).*cos(Fai+fai00a6)).*cos(31.*Fai)+...
   exp(sk7.*1i.*k.*sin(xita).*cos(Fai+fai00a7)).*exp(1i.*31.*Fai)+...
   exp(sk8.*1i.*k.*sin(xita).*cos(Fai+fai00a8)).*exp(1i.*31.*Fai)+...
   exp(sk9.*1i.*k.*sin(xita).*cos(Fai+fai00a9)).*exp(1i.*31.*Fai)+...
   exp(sk10.*1i.*k.*sin(xita).*cos(Fai+fai00a10)).*exp(1i.*31.*Fai)+...
   1.25.*exp(sk11.*1i.*k.*sin(xita).*cos(Fai+fai00a11)).*cos(31.*Fai)+...
   exp(sk12.*1i.*k.*sin(xita).*cos(Fai+fai00a12)).*exp(1i.*31.*Fai)+...
   exp(sk13.*1i.*k.*sin(xita).*cos(Fai+fai00a13)).*exp(1i.*31.*Fai)+...
   exp(sk14.*1i.*k.*sin(xita).*cos(Fai+fai00a14)).*exp(1i.*31.*Fai)+...
   1.25.*exp(sk15.*1i.*k.*sin(xita).*cos(Fai+fai00a15)).*cos(31.*Fai)+...
   exp(sk16.*1i.*k.*sin(xita).*cos(Fai+fai00a16)).*exp(1i.*31.*Fai)+...
   exp(sk17.*1i.*k.*sin(xita).*cos(Fai+fai00a17)).*exp(1i.*31.*Fai)+...
   exp(sk18.*1i.*k.*sin(xita).*cos(Fai+fai00a18)).*exp(1i.*31.*Fai)+...
   1.25.*exp(sk19.*1i.*k.*sin(xita).*cos(Fai+fai00a19)).*cos(31.*Fai)+...
   exp(sk20.*1i.*k.*sin(xita).*cos(Fai+fai00a20)).*exp(1i.*31.*Fai)+...
   exp(sk21.*1i.*k.*sin(xita).*cos(Fai+fai00a21)).*exp(1i.*31.*Fai)+...
   exp(sk22.*1i.*k.*sin(xita).*cos(Fai+fai00a22)).*exp(1i.*31.*Fai)+...
   1.25.*exp(sk23.*1i.*k.*sin(xita).*cos(Fai+fai00a23)).*cos(31.*Fai)+...
   exp(sk24.*1i.*k.*sin(xita).*cos(Fai+fai00a24)).*exp(1i.*31.*Fai)+...
   exp(sk25.*1i.*k.*sin(xita).*cos(Fai+fai00a25)).*exp(1i.*31.*Fai)+...
   exp(sk26.*1i.*k.*sin(xita).*cos(Fai+fai00a26)).*exp(1i.*31.*Fai)+...
   1.25.*exp(sk27.*1i.*k.*sin(xita).*cos(Fai+fai00a27)).*cos(31.*Fai)+...
   exp(sk28.*1i.*k.*sin(xita).*cos(Fai+fai00a28)).*exp(1i.*31.*Fai)+...
   exp(sk29.*1i.*k.*sin(xita).*cos(Fai+fai00a29)).*exp(1i.*31.*Fai)+...
   exp(sk30.*1i.*k.*sin(xita).*cos(Fai+fai00a30)).*exp(1i.*31.*Fai)+...
   exp(sk31.*1i.*k.*sin(xita).*cos(Fai+fai00a31)).*exp(1i.*31.*Fai)+...
   exp(sk32.*1i.*k.*sin(xita).*cos(Fai+fai00a32)).*exp(1i.*31.*Fai)+...
   exp(sk33.*1i.*k.*sin(xita).*cos(Fai+fai00a33)).*exp(1i.*31.*Fai)+...
   exp(sk34.*1i.*k.*sin(xita).*cos(Fai+fai00a34)).*exp(1i.*31.*Fai)+...
   exp(sk35.*1i.*k.*sin(xita).*cos(Fai+fai00a35)).*exp(1i.*31.*Fai)+...
   exp(sk36.*1i.*k.*sin(xita).*cos(Fai+fai00a36)).*exp(1i.*31.*Fai)+...
   exp(sk37.*1i.*k.*sin(xita).*cos(Fai+fai00a37)).*exp(1i.*31.*Fai)+...
   exp(sk38.*1i.*k.*sin(xita).*cos(Fai+fai00a38)).*exp(1i.*31.*Fai)+...
   exp(sk39.*1i.*k.*sin(xita).*cos(Fai+fai00a39)).*exp(1i.*31.*Fai)+...
   exp(sk40.*1i.*k.*sin(xita).*cos(Fai+fai00a40)).*exp(1i.*31.*Fai)+...
   exp(sk41.*1i.*k.*sin(xita).*cos(Fai+fai00a41)).*exp(1i.*31.*Fai);
Pa=Pa./(41);           % Amplitude normalisation
%
Phaseangle=angle(Pa);
Paphase=exp(1i.*Phaseangle);          % Extract phase only

% Amplitude-mode extraction (see Supplement Eqs.(6)(7))
Pb1 = real(Pa);
Pb2 = imag(Pa);
Amp=(Pb1.^2+Pb2.^2);
AmpF=acos(sqrt(Amp));

%
faiimag=angle(besselj(10,50.*k.*(sin(xita)./sin(sita))).*cos(200.*Fai));   % parameters: 10, 60, 100
Timag=exp(1i.*faiimag);

l0=Paphase.*cos(AmpF)+...
   Paphase.*sin(1.*AmpF).*1i.*Timag;
%%

E0=l0.*1.*exp(-r.^2.*(sin(xita)./sin(sita)).^2).*besselj(1,2.*r.*sin(xita)./sin(sita));   % Supplement Eq.(2): l0(theta)
Econt=sqrt(cos(xita)).*exp(-1i.*k.*p.*sin(xita).*cos(Fai-daF)).*exp(1i.*k.*z.*cos(xita)).*sin(xita).*dxita.*dFai;   % 1st exp: Supplement Eq.(1) (product-to-sum); Fai=azimuth, daF=polar angle
Econtx=Econt.*VVB_x;
Econty=Econt.*VVB_y;          % Supplement Eq.(3): incident light after modulation

%%
%E
% Supplement Eq.(4): VX, VY expressions; multiply V to obtain full Eq.(1) in supplement
             % y-component
             Ei1y=E0.*Econty.*cos(Fai).*sin(Fai).*(cos(xita)-1);
             Eiy(kk,ii)=sum(Ei1y)+Eiy(kk,ii);
             Ej1y=-E0.*Econty.*(1-(1-cos(xita)).*(sin(Fai)).^2);
             Ejy(kk,ii)=sum(Ej1y)+Ejy(kk,ii);
             Ek1y=E0.*Econty.*sin(Fai).*sin(xita);
             Eky(kk,ii)=sum(Ek1y)+Eky(kk,ii);
             % x-component
             Ei1=-E0.*Econtx.*(cos(xita)+(1-cos(xita)).*(sin(Fai)).^2);
             Ei(kk,ii)=sum(Ei1)+Ei(kk,ii);
             Ej1=E0.*Econtx.*cos(Fai).*sin(Fai).*(cos(xita)-1);
             Ej(kk,ii)=sum(Ej1)+Ej(kk,ii);
             Ek1=E0.*Econtx.*cos(Fai).*sin(xita);
             Ek(kk,ii)=sum(Ek1)+Ek(kk,ii);
        end
% Square the field to obtain intensity
        Ix(kk,ii)=(Ei(kk,ii)+Eiy(kk,ii))*conj(Ei(kk,ii)+Eiy(kk,ii));
        Iy(kk,ii)=(Ej(kk,ii)+Ejy(kk,ii))*conj(Ej(kk,ii)+Ejy(kk,ii));
        Iz(kk,ii)=(Ek(kk,ii)+Eky(kk,ii))*conj(Ek(kk,ii)+Eky(kk,ii));
        It(kk,ii)= Ix(kk,ii)+Iy(kk,ii)+Iz(kk,ii);
    end
end
toc

% Fig.1-4: intensity distributions in x, y, z and total
figure (1)
pcolor(x,y,(Ix)/max(max(It)));
colormap hot;
clim([0 1]);
shading interp
axis square;
axis tight;
axis off;
set(gcf, 'PaperUnits', 'centimeters','PaperSize', [5.2 5.2], 'PaperPosition', [0 0 5.2 5.2]);
set(gcf, 'Units', 'centimeters', 'Position', [10 8 3*6 3*6]);
set(gca,'DataAspectRatio',[1 1 1])

%
figure (2)
pcolor(x,y,(Iy)/max(max(It)));
colormap hot;
clim([0 1]);
shading interp
axis square;
axis tight;
axis off;
set(gcf, 'PaperUnits', 'centimeters','PaperSize', [5.2 5.2], 'PaperPosition', [0 0 5.2 5.2]);
set(gcf, 'Units', 'centimeters', 'Position', [10 8 3*6 3*6]);
set(gca,'DataAspectRatio',[1 1 1])

% figure (3)
% pcolor(x,y,(Iz)/max(max(It)));
% colormap hot;
% shading interp
% axis square;
% axis tight;
% set(gcf, 'PaperUnits', 'centimeters','PaperSize', [5.2 5.2], 'PaperPosition', [0 0 5.2 5.2]);
% set(gcf, 'Units', 'centimeters', 'Position', [10 8 3*6 3*6]);
% set(gca,'DataAspectRatio',[1 1 1])

figure (4)
pcolor(x,y,(It)/max(max(It)));
colormap hot;
clim([0 1]);
shading interp
axis square;
axis tight;
set(gcf, 'PaperUnits', 'centimeters','PaperSize', [5.2 5.2], 'PaperPosition', [0 0 5.2 5.2]);
set(gcf, 'Units', 'centimeters', 'Position', [10 8 18 18]);
set(gca,'DataAspectRatio',[1 1 1])
xlabel('x/λ', 'Fontsize', 10, 'Fontname', 'Times New Roman');   % lateral direction
ylabel('y/λ', 'Fontsize', 10, 'Fontname', 'Times New Roman');
colorbar;