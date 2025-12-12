clear all;
close all;
clc 
tic
NA=0.01; 
n=1;
sita=asin(NA/n);
nx=1080;
ny=1080;
x=linspace(-1.02,1.02,nx);
y=linspace(-1.02,1.02,ny);
Ei=zeros(ny,nx);
Ej=zeros(ny,nx);
Ek=zeros(ny,nx);
m=32;
k=2*pi;
%parameters setting
%% 
%Generate the phase distribution，r is distance，fai is angle，Q is azimuthal angle,Fai is non-negative angle
for ii=1:nx  
    ii
for kk=1:ny

           r=sqrt(x(ii).^2+y(kk).^2);
       R=1;
       Q=asin(r.*NA./R);
    
       Fai=atan2(y(kk),x(ii));
       if y(kk)>0
       Fai=Fai;
       elseif y(kk)<0
       Fai=2*pi+Fai;
       end
%% 
% This is correspoding to VOP simulation.m file.
sk1=0;fai00a1=0; sk2=100;fai00a2=0;sk3=200;fai00a3=0;sk4=300;fai00a4=0;
sk5=100;fai00a5=pi;sk6=200;fai00a6=pi;sk7=300;fai00a7=pi;%中横

sk8=316;fai00a8=-18.4*pi/180;sk9=316;fai00a9=-161.6*pi/180;sk10=316;fai00a10=18.4*pi/180;sk11=316;fai00a11=161.6*pi/180;
sk12=361;fai00a12=-33.7*pi/180;sk13=361;fai00a13=-146.3*pi/180;sk14=361;fai00a14=33.7*pi/180;sk15=361;fai00a15=146.3*pi/180;
sk16=424;fai00a16=-45*pi/180;sk17=424;fai00a17=-135*pi/180;sk18=424;fai00a18=45*pi/180;sk19=424;fai00a19=135*pi/180;
sk20=500;fai00a20=-53.1*pi/180;sk21=500;fai00a21=-126.9*pi/180;sk22=500;fai00a22=53.1*pi/180;sk23=500;fai00a23=126.9*pi/180;
sk24=583;fai00a24=-59*pi/180;sk25=583;fai00a25=-121*pi/180;sk26=583;fai00a26=59*pi/180;sk27=583;fai00a27=121*pi/180;
sk28=671;fai00a28=-63.4*pi/180;sk29=671;fai00a29=-116.6*pi/180;sk30=671;fai00a30=63.4*pi/180;sk31=671;fai00a31=116.6*pi/180;

sk32=632;fai00a32=-71.6*pi/180;sk33=632;fai00a33=-108.4*pi/180;sk34=632;fai00a34=71.6*pi/180;sk35=632;fai00a35=108.4*pi/180;
sk36=608;fai00a36=-80.5*pi/180;sk37=608;fai00a37=-99.5*pi/180;sk38=608;fai00a38=80.5*pi/180;sk39=608;fai00a39=99.5*pi/180;
sk40=600;fai00a40=-pi/2;sk41=600;fai00a41=pi/2;




Pa=1.25.*exp(sk1.*1i.*k.*sin(Q).*cos(Fai+fai00a1)).*cos((m-1).*Fai)+...
                     1.25.*exp(sk2.*1i.*k.*sin(Q).*cos(Fai+fai00a2)).*cos((m-1).*Fai)+...
                     1.25.*exp(sk3.*1i.*k.*sin(Q).*cos(Fai+fai00a3)).*cos((m-1).*Fai)+...
                     exp(sk4.*1i.*k.*sin(Q).*cos(Fai+fai00a4)).*exp(1i.*(m-1).*Fai)+...
                     1.25.*exp(sk5.*1i.*k.*sin(Q).*cos(Fai+fai00a5)).*cos((m-1).*Fai)+...
                     1.25.*exp(sk6.*1i.*k.*sin(Q).*cos(Fai+fai00a6)).*cos((m-1).*Fai)+...
                     exp(sk7.*1i.*k.*sin(Q).*cos(Fai+fai00a7)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk8.*1i.*k.*sin(Q).*cos(Fai+fai00a8)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk9.*1i.*k.*sin(Q).*cos(Fai+fai00a9)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk10.*1i.*k.*sin(Q).*cos(Fai+fai00a10)).*exp(1i.*(m-1).*Fai)+...
                     1.25.*exp(sk11.*1i.*k.*sin(Q).*cos(Fai+fai00a11)).*cos((m-1).*Fai)+...
                     exp(sk12.*1i.*k.*sin(Q).*cos(Fai+fai00a12)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk13.*1i.*k.*sin(Q).*cos(Fai+fai00a13)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk14.*1i.*k.*sin(Q).*cos(Fai+fai00a14)).*exp(1i.*(m-1).*Fai)+...
                     1.25.*exp(sk15.*1i.*k.*sin(Q).*cos(Fai+fai00a15)).*cos((m-1).*Fai)+...
                     exp(sk16.*1i.*k.*sin(Q).*cos(Fai+fai00a16)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk17.*1i.*k.*sin(Q).*cos(Fai+fai00a17)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk18.*1i.*k.*sin(Q).*cos(Fai+fai00a18)).*exp(1i.*(m-1).*Fai)+...
                     1.25.*exp(sk19.*1i.*k.*sin(Q).*cos(Fai+fai00a19)).*cos((m-1).*Fai)+...
                     exp(sk20.*1i.*k.*sin(Q).*cos(Fai+fai00a20)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk21.*1i.*k.*sin(Q).*cos(Fai+fai00a21)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk22.*1i.*k.*sin(Q).*cos(Fai+fai00a22)).*exp(1i.*(m-1).*Fai)+...
                     1.25.*exp(sk23.*1i.*k.*sin(Q).*cos(Fai+fai00a23)).*cos((m-1).*Fai)+...
                     exp(sk24.*1i.*k.*sin(Q).*cos(Fai+fai00a24)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk25.*1i.*k.*sin(Q).*cos(Fai+fai00a25)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk26.*1i.*k.*sin(Q).*cos(Fai+fai00a26)).*exp(1i.*(m-1).*Fai)+...
                     1.25.*exp(sk27.*1i.*k.*sin(Q).*cos(Fai+fai00a27)).*cos((m-1).*Fai)+...
                     exp(sk28.*1i.*k.*sin(Q).*cos(Fai+fai00a28)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk29.*1i.*k.*sin(Q).*cos(Fai+fai00a29)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk30.*1i.*k.*sin(Q).*cos(Fai+fai00a30)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk31.*1i.*k.*sin(Q).*cos(Fai+fai00a31)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk32.*1i.*k.*sin(Q).*cos(Fai+fai00a32)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk33.*1i.*k.*sin(Q).*cos(Fai+fai00a33)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk34.*1i.*k.*sin(Q).*cos(Fai+fai00a34)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk35.*1i.*k.*sin(Q).*cos(Fai+fai00a35)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk36.*1i.*k.*sin(Q).*cos(Fai+fai00a36)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk37.*1i.*k.*sin(Q).*cos(Fai+fai00a37)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk38.*1i.*k.*sin(Q).*cos(Fai+fai00a38)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk39.*1i.*k.*sin(Q).*cos(Fai+fai00a39)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk40.*1i.*k.*sin(Q).*cos(Fai+fai00a40)).*exp(1i.*(m-1).*Fai)+...
                     exp(sk41.*1i.*k.*sin(Q).*cos(Fai+fai00a41)).*exp(1i.*(m-1).*Fai);
Pa=Pa./(41);
%
           Phaseangle=angle(Pa);
           Paphase=exp(1i.*Phaseangle);

%
           Pb1 =  real(Pa);
           Pb2 =  imag(Pa);

           Amp=(Pb1.^2+Pb2.^2);
           AmpF=acos(sqrt(Amp));

%
           faiimag=angle(besselj(10,50.*k.*(sin(Q)./sin(sita))).*cos(200.*Fai)); %三点10，60，100
           Timag=exp(1i.*faiimag);

l0=Paphase.*cos(AmpF)+...
   Paphase.*sin(1.*AmpF).*1i.*Timag;
             x1=real(l0);
             x2=imag(l0);            
%              
             
%%
            ssp=atan2(x2,x1);        %phase            
            ssa= sqrt(x1.^2+x2.^2);  %amp
            %%


            if x2>0
                ssp=ssp;
            elseif x2<0
                ssp=2*pi+ssp;
            end
         
            %%
            ratio=1.*ssp./(2.*pi);   %in case of linear phase modulation

       %foci      

             if r>1&&r<1.02
                 Isp(kk,ii)=0;
               
             elseif r>1.02
                 Isp(kk,ii)=255;
                
             elseif r<=1
                 Isp(kk,ii)= ratio.*255;  
             end
           if r>1&&r<1.02  
           Isa(kk,ii)= 0;
          elseif r>1.02
              Isa(kk,ii)= 1;
          else
           Isa(kk,ii)= 1.*ssa;
          end
      end  
end

%%
 % figure (1)
colormap gray;
pcolor(x,y,abs(Isa)/max(max(Isa)));
shading interp
axis square;
axis tight;
axis off
colorbar
figure
% colormap jet;
Isp=flipdim(Isp,1);
imshow(abs(Isp)/max(max(Isp)));colormap jet;
imwrite(abs(Isp)/max(max(Isp)),'m1=3.bmp');colormap jet; 
colorbar