prompt = {...
    '水深 Hw (m)', '井深 H (m)', ...
    '测试管柱内径 rti (m)', '测试管柱外径 rto (m)', ...
    '隔水管内径 rci (m)', '隔水管外径 rco (m)', ...
    '井眼半径 rw (m)', '时间步长 ts (s)', '井深步长 hs (m)', ...
    '标况气相产量 Qg (m3/d)', '标况液相产量 Qw (m3/d)', ...
    '气相初始密度 ρg (kg/m3)', '液相初始密度 ρw (kg/m3)', ...
    '气液界面张力 σ (N/m)', '气层温度 Tg (K)', ...
    '气层压力 Pg (MPa)', '泥线温度 Tm (K)', ...
    '海面温度 Ts0 (K)', '摩阻系数 f', ...
    '地温梯度 G (K/m)', '气相初始粘度 μg (Pa·s)', ...
    '液相初始粘度 μw (Pa·s)'};
dlgtitle = '请输入初始参数';
dims = [1 50];
default_input = repmat({'0'}, 1, length(prompt));
answer = inputdlg(prompt, dlgtitle, dims, default_input);
if isempty(answer)
    error('用户取消输入。程序终止。');
end
input_vals = str2double(answer);
if any(isnan(input_vals))
    error('存在非数值输入，请重新运行并检查每一项。');
end
[Hw, H, rti, rto, rci, rco, rw, ts, hs, ...
 Qg, Qw, rho_g, rho_w, sigma, Tg, Pg, ...
 Tm, Ts0, f, G, mu_g, mu_w] = deal(input_vals(:));
kt = 43.75;       
kc = 43.75;       
kf = 2.5;        
kg = 0.032;      
Mw = 0.018;      
Mg = 0.016;     
Mh = 0.12;        
Cg = 2220;       
Cw = 4180;        
TD = 1.5;
hs_w = 5;        
e = 0.2e-3;      
g = 9.81;
Cm = 3930; 
dpi = 0.108;
dpo = 0.127; 
dw = 0.2286; 
dzi = 0.073; 
dzo = 0.165; 
dgshi = 0.482; 
dgsho = 0.508;
jshpi = 0.2244; 
jshpo = 0.2445;
Hsea = 1772; 
dT = 0.1;
Htop = 122; 
Hdown = 180; 
Hmid = 150; 
Tmud = 2.8; 
roum = 1050;
hf = 2.25; 
hp = 43.75; 
hm = 0.60; 
Apzg = 3.1416 * dpi^2 / 4; 
Apzt = 3.1416 * dzi^2 / 4; 
Aazt = (dw^2 - dzo^2) * 3.1416 / 4; 
Aazg = (dw^2 - dpo^2) * 3.1416 / 4; 
Aatg = (jshpi^2 - dpo^2) * 3.1416 / 4; 
Aagsh = (dgshi^2 - dpo^2) * 3.1416 / 4; 
rouc = 2500; 
rouh = 910; 
Nh = 6.0; 
Tin = 25; 
Qm = 15;
fi = 0.006918; 
fo = 0.03956; 
fti = 0.006918; 
fto = 0.06391; 
vpzg = Qm * 0.001 / Apzg; 
vpzt = Qm * 0.001 / Apzt; 
vazt = Qm * 0.001 / Aazt; 
vazg = Qm * 0.001 / Aazg; 
vatg = Qm * 0.001 / Aatg; 
vagsh2 = Qm * 0.001 / Aagsh; 
dc = 6; 
dcmax = 10;
ROP = 20; 
Hzj = 20; 
Hzx = 186; 
Hshp = 246; 
Lpzt = 60; 
Hqczj = 20; 
Hqczx = 265; 
Hqcshp = 329; 
Lpzg = Hsea + Hzj + Hzx + Hshp - Lpzt; 
Lpqczg = Hsea + Hqczj + Hqczx + Hqcshp - Lpzt; 
miu = 15; 
miux = 20; 
roux = 1055; 
rouxzg = 1083; 
rouxzt = 1110; 
vrs = 0.0707 * dcmax * 0.1 * (rouc/1000 - roux/1000)^(2/3) / (0.001 * roux)^(1/3) / (0.001 * miux)^(1/3);
vagsh = vrs * 2 * 1.1; 
tazt = Lpzt / (vazt - vrs);
tazg = (Hshp - Lpzt) / (vazg - vrs);
tatg = (Hzj + Hzx) / (vatg - vrs);
tagsh = Hsea / (vagsh - vrs);
tchi = tazt + tazg + tatg + tagsh;
Vyx = 3.1416 * ROP * tchi * dw^2 / 4 / 3600;
Vyxave = Vyx / (Lpzg + Lpzt);
Cazt = Vyxave / Aazt;
Cazg = Vyxave / Aazg;
Catg = Vyxave / Aatg;
Cagsh = Vyxave / Aagsh;
rouzt = Cazt * rouc + (1 - Cazt) * roum;
rouzg = Cazg * rouc + (1 - Cazg) * roum;
routg = Catg * rouc + (1 - Catg) * roum;
rougsh = Cagsh * rouc + (1 - Cagsh) * roum;
z = 0:hs:H;
h=0:1:H;
Ts1=22;
Tspring=0.2 + (h>=0 & h<200).*(Ts1.*(200-h)+13.7.*h)./200+(h>=200 & h<=H).*(37.09./(1+exp((h+130.14)./402.73))+2.31);
plot(Tspring,h,'Linewidth',2);
set(gca,'YDir','reverse'); 
hold on
Ts2=30;
Tsummer=0.2 + Ts2.*(h>=0 & h<20)+(h>=20 & h<200).*(Ts2.*(200-h)+13.7.*(h-20))./180+(h>=200 & h<=H).*(37.09./(1+exp((h+130.14)./402.73))+2.31);
plot(Tsummer,h,'Linewidth',2);
set(gca,'YDir','reverse'); 
hold on
Ts3=26;
Tautumn=0.2 + Ts3.*(h>=0 & h<50)+(h>=50 & h<200).*(Ts3.*(200-h)+13.7.*(h-50))./150+(h>=200 & h<=H).*(37.09./(1+exp((h+130.14)./402.73))+2.31);
plot(Tautumn,h,'Linewidth',2);
set(gca,'YDir','reverse'); 
hold on
Ts4=22;
Twinter=0.2 + Ts4.*(h>=0 & h<100)+(h>=100 & h<200).*(Ts4.*(200-h)+13.7.*(h-100))./100+(h>=200 & h<=H).*(37.09./(1+exp((h+130.14)./402.73))+2.31);
plot(Twinter,h,'Linewidth',2);
set(gca,'YDir','reverse'); 
legend('location','east','春季','夏季','秋季','冬季');
Regshi = 1000 * roum * vpzg * dpi / miu; 
Regsho = 1000 * rougsh * vagsh * (dgshi - dpo) / miux; 
Prgshi = 0.001 * miu * Cm / hm; 
Prgsho = 0.001 * miux * Cm / hm; 
Nfgshi = 0.023 * (Regshi)^0.8 * (Prgshi)^0.3333; 
Nfgsho = 0.023 * (Regsho)^0.8 * (Prgsho)^0.3333; 
hmgshi = Nfgshi * hm / dpi; 
hmgsho = Nfgsho * hm / (dgshi - dpo); 
Utgsh = 1 / (1/hmgsho + dpo/(dpi * hmgshi)); 
hseao = 0.683 * (Regsho)^0.466 * (Prgsho)^0.33 * 0.25 / dgsho; 
hseai = Nfgsho * hm / dgshi; 
Ue = 1 / (1/hseao + dgsho/(dgshi * hseai)); 
Retgi = 1000 * roum * vpzg * dpi / miu; 
Retgo = 1000 * routg * vatg * (jshpi - dpo) / miux; 
Prtgi = 0.001 * miu * Cm / hm; 
Prtgo = 0.001 * miux * Cm / hm; 
Nftgi = 0.023 * (Retgi)^0.8 * (Prtgi)^0.3333; 
Nftgo = 0.023 * (Retgo)^0.8 * (Prtgo)^0.3333; 
hmtgi = Nftgi * hm / dpi;
hmtgo = Nftgo * hm / (jshpi - dpo); 
Uttg = 1 / (1/hmtgo + dpo/(dpi * hmtgi)); 
Rezti = 1000 * roum * vpzt * dzi / miu; 
Rezto = 1000 * rouzt * vazt * (dw - dzo) / miux; 
Przti = 0.001 * miu * Cm / hm; 
Przto = 0.001 * miux * Cm / hm; 
Nfzti = 0.023 * (Rezti)^0.8 * (Przti)^0.3333; 
Nfzto = 0.023 * (Rezto)^0.8 * (Przto)^0.3333; 
hmzti = Nfzti * hm / dzi; 
hmzto = Nfzto * hm / (dw - dzo); 
Utzt = 1 / (1/hmzto + dzo/(dzi * hmzti)); 
Uf1 = 4.12 * hf / dw;
Uf2 = 0.027 * (Retgo)^0.8 * (Prtgo)^0.3333 * hf / dw;
Nz = length(z);
Tf = zeros(1, Nz);  
P = zeros(1, Nz);   
rho_gz = zeros(1,Nz);
mu_gz = zeros(1,Nz);
v = zeros(1,Nz);
Zg = zeros(1,Nz);
Eg = ones(1,Nz)*0.95; 
Ew = 1 - Eg;
A = pi * (rti^2);
v0 = Qg / 86400 / A;  
Tf(1) = Tg;
P(1) = Pg * 1e6;
for i = 2:Nz
    dz = z(i) - z(i-1);
    hsea = z(i);
    if z(i) <= Hw
        if hsea <= 200
            Tsea = (Ts0 - 273.15)*(200 - hsea)/100 + 13.7*(hsea - 100)/100 + 273.15;
        else
            Tsea = 37.09/(1 + exp((hsea + 130.14)/402.73)) - 270.84 + 273.15;
        end
        Tenv = Tsea;
    else
        Tfor = Tm + G*(z(i)-Hw);
        Tenv = Tfor;
    end
hold off
    Zg(i-1) = 1 - 0.005 * (P(i-1)/1e6 - 1); 
    rho_m = rho_g * Eg(i-1) + rho_w * Ew(i-1);
    mu_mix = mu_g * Eg(i-1) + mu_w * Ew(i-1);
    Re = rho_m*v(i-1)*2*rti/mu_mix;
    Pr = mu_g * Cg / kg;
    hi = 0.023 * Re^0.8 * Pr^0.33;
    if z(i) <= Hw
        Ut = rto/rti/hi + rto*log(rto/rti)/kt + rto*log(rco/rci)/kc + rto/rco/hs_w;
        B = 1/(2*pi*rto*Ut);
        Jr = -Tf(i-1)/Cg/Zg(i-1)/rho_g;
        Cm = Qg*rho_g*Cg/(Qg+Qw) + Qw*rho_w*Cw/(Qg+Qw);
        dTf_dz = 1/(Qg*rho_g*Cg)*((Tf(i-1) - Tenv)/B) + Jr*(P(i-1) - P(i-1))/dz - 1/Cm*(-g);
    else
        Ut = rto/rti/hi + rto*log(rto/rti)/kt + rto/rw/kf;
        A_t = (kt + rto*Ut*TD)/(2*pi*rto*Ut*kt);
        Jr = -Tf(i-1)/Cg/Zg(i-1)/rho_g;
        Cm = Qg*rho_g*Cg/(Qg+Qw) + Qw*rho_w*Cw/(Qg+Qw);
        dTf_dz = 1/(Qg*rho_g*Cg)*((Tf(i-1) - Tenv)/A_t) + Jr*(P(i-1) - P(i-1))/dz - 1/Cm*(-g);
    end
    Tf(i) = Tf(i-1) - dTf_dz*dz;
    dpdz = rho_m * g + f * rho_m * v(i-1)^2 / (4*rti);
    P(i) = P(i-1) - dpdz * dz;
    v(i) = v(i-1);  
    rho_gz(i) = rho_g / Zg(i-1);
    mu_gz(i) = mu_g; 
end
figure('Name','温度与压力分布','NumberTitle','off');
subplot(1,2,1);
plot(Tf, z);
xlabel('温度 (K)'); ylabel('井深 (m)'); title('井温分布');
set(gca, 'YDir','reverse');
grid on;
subplot(1,2,2);
plot(P/1e6, z);
xlabel('压力 (MPa)'); ylabel('井深 (m)'); title('井压分布');
set(gca, 'YDir','reverse');
grid on;
result.T = Tf;
result.P = P;
result.z = z;
result.rho_g = rho_gz;
result.mu_g = mu_gz;
result.v = v;
result.Zg = Zg;
save('gaswell_temp_pressure_result.mat', 'result');
writetable(struct2table(result), 'gaswell_temp_pressure_result.csv');
m = 2500;
n = 2;
theta = zeros(m,n);
theta(1:1793,1) = 0;
for i = 1794:1813
    theta(i,1) = theta(i-1,1) + 0.3;
end
for i = 1814:1853
    theta(i,1) = theta(i-1,1) + 0.4;
end
for i = 1854:1978
    theta(i,1) = theta(i-1,1) + 0.54;
end
theta(1979:2224,1) = 90;
theta1 = zeros(m,n);
theta1(1:1793,1) = 0;
for i = 1794:1953
    theta1(i,1) = theta1(i-1,1) + 0.29;
end
for i = 1954:2058
    theta1(i,1) = theta1(i-1,1) + 0.39;
end
theta1(2059:2387,1) = 87.35;
dh = 20; 
DH = zeros(m,n);
DH(1,1) = 0;
for i = 2:1793
    DH(i,1) = DH(i-1,1) + 1;
end
for i = 1794:1978
    DH(i,1) = DH(i-1,1) + cos(3.1416 * theta(i,1) / 180);
end
for i = 1979:2224
    DH(i,1) = DH(i-1,1) + 0.046;
end
Tpd = zeros(m,n);
Tpu = zeros(m,n);
Tad = zeros(m,n);
Tau = zeros(m,n);
Tpu(1,1) = Tin + 273.15; %入口温度设置为20℃
Tpd(1,1) = Tin + 273.15;
for i = 2:1773
    Tpd(i,1) = (Cm * roum * Qm * 0.001 * Tpu(i-1,1) + 2 * 3.1416 * (dpi/2) * Utgsh * (273.15 + Tspring(1,i)) + Wfi) / (Cm * roum * Qm * 0.001 + 2 * 3.1416 * (dpi/2) * Utgsh);
    Tpu(i,1) = Tpd(i,1);
end
Tf = zeros(m,n); 
Tf(1773,1) = 273.15 + Tspring(1,1773);
for i = 1774:1978
    Tf(i,1) = Tf(i-1,1) + dT * (DH(i,1) - DH(i-1,1));
end
Tf(1979:2224,1) = 290.44;
for i = 1774:2164
    Tpd(i,1) = (Cm * roum * Qm * 0.001 * Tpu(i-1,1) + 2 * 3.1416 * (dpi/2) * Uttg * Tf(i,1) + Wfi) / (Cm * roum * Qm * 0.001 + 2 * 3.1416 * (dpi/2) * Uttg);
    Tpu(i,1) = Tpd(i,1);
end
for i = 2165:2224
    Tpd(i,1) = (Cm * roum * Qm * 0.001 * Tpu(i-1,1) + 2 * 3.1416 * (dzi/2) * Utzt * Tf(i,1) + Wfti) / (Cm * roum * Qm * 0.001 + 2 * 3.1416 * (dzi/2) * Utzt);
    Tpu(i,1) = Tpd(i,1);
end
Cf = 800; 
aerfa = hf / (rouc * Cf);
ft = zeros(36000,1);
for t = 1:36000
    if t < 13935
        ft(t,1) = 1.2181 * (aerfa * t / (dw/2)^2)^0.5 * (1 - 0.3 * (aerfa * t / (dw/2)^2)^0.5); 
    else
        ft(t,1) = (0.4036 + 0.5 * log(aerfa * t / (dw/2)^2)) * (1 + 0.6/(aerfa * t / (dw/2)^2)); 
    end
end
Tad(2224,1) = Tpd(2224,1);
Tau(2224,1) = Tpd(2224,1);
fta = 1352;
for i = 2223:-1:2165
    Tau(i,1) = ((Cm * rouzt * Qm * 0.001 - 2 * 3.1416 * (dzo/2) * Utzt - (2 * 3.1416 * hf * Uf1)/(Uf1 * (dw/2) * ft(fta,1) + 2 * hf)) * Tad(i+1,1) + 2 * 3.1416 * (dzo/2) * Utzt * Tpd(i+1,1) + 2 * 3.1416 * hf * Uf1 * Tf(i+1,1)/(Uf1 * (dw/2) * ft(fta,1) + 2 * hf) + Wfto) / (Cm * rouzt * Qm * 0.001);
    Tad(i,1) = Tau(i,1);
    fta = fta + 1;
end
ftb = 1452;
for i = 2164:-1:1979
    Tau(i,1) = ((Cm * rouzg * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Uttg - (2 * 3.1416 * hf * Uf1)/(Uf1 * (dw/2) * ft(ftb,1) + 2 * hf)) * Tad(i+1,1) + 2 * 3.1416 * (dpo/2) * Uttg * Tpd(i+1,1) + 2 * 3.1416 * hf * Uf1 * Tf(i+1,1)/(Uf1 * (dw/2) * ft(ftb,1) + 2 * hf) + Wfo) / (Cm * rouzg * Qm * 0.001);
    Tad(i,1) = Tau(i,1);
    ftb = ftb + 2;
end
ftc = 1650;
for i = 1978:-1:1773
    Tau(i,1) = ((Cm * routg * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Uttg - (2 * 3.1416 * hf * Uf1)/(Uf1 * (jshpi/2) * ft(ftc,1) + 2 * hf)) * Tad(i+1,1) + 2 * 3.1416 * (dpo/2) * Uttg * Tpd(i+1,1) + 2 * 3.1416 * hf * Uf1 * Tf(i+1,1)/(Uf1 * (jshpi/2) * ft(ftc,1) + 2 * hf) + Wfpo) / (Cm * routg * Qm * 0.001);
    Tad(i,1) = Tau(i,1);
    ftc = ftc + 2;
end
for i = 1772:-1:1
    Tau(i,1) = ((Cm * rougsh * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Utgsh - 2 * 3.1416 * (dgshi/2) * Ue) * Tad(i+1,1) + 2 * 3.1416 * (dpo/2) * Utgsh * Tpd(i+1,1) + 2 * 3.1416 * (dgshi/2) * Ue * (273.15 + Tspring(1,i+1)) + Wfo) / (Cm * rougsh * Qm * 0.001);
    Tad(i,1) = Tau(i,1);
end
figure1 = plot(Tpd(1:2224,1),0:1:2223, 'Linewidth',2);
hold on
figure2 = plot(Tau(1:2224,1),0:1:2223, 'Linewidth',2);
hold off
set(gca,'YDir','reverse'); 
Tpd2 = zeros(m,n);
Tpu2 = zeros(m,n);
Tpu2(1,1) = Tin + 273.15; 
Tpd2(1,1) = Tin + 273.15;
for i = 2:1773
    Tpd2(i,1) = (Cm * roum * Qm * 0.001 * Tpu2(i-1,1) + 2 * 3.1416 * (dpi/2) * Utgsh * Tad(i,1) + Wfi) / (Cm * roum * Qm * 0.001 + 2 * 3.1416 * (dpi/2) * Utgsh);
    Tpu2(i,1) = Tpd2(i,1);
end
for i = 1774:2164
    Tpd2(i,1) = (Cm * roum * Qm * 0.001 * Tpu2(i-1,1) + 2 * 3.1416 * (dpi/2) * Uttg * Tad(i,1) + Wfi) / (Cm * roum * Qm * 0.001 + 2 * 3.1416 * (dpi/2) * Uttg);
    Tpu2(i,1) = Tpd2(i,1);
end
for i = 2165:2224
    Tpd2(i,1) = (Cm * roum * Qm * 0.001 * Tpu2(i-1,1) + 2 * 3.1416 * (dzi/2) * Utzt * Tad(i,1) + Wfi) / (Cm * roum * Qm * 0.001 + 2 * 3.1416 * (dzi/2) * Utzt);
    Tpu2(i,1) = Tpd2(i,1);
end
Tad2 = zeros(m,n);
Tud2 = zeros(m,n);
Tad2(2224,1) = Tpd2(2224,1);
Tau2(2224,1) = Tpd2(2224,1);
fta = 6000;
for i = 2223:-1:2165
    Tau2(i,1) = ((Cm * rouzt * Qm * 0.001 - 2 * 3.1416 * (dzo/2) * Utzt - (2 * 3.1416 * hf * Uf1)/(Uf1 * (dw/2) * ft(fta,1) + 2 * hf)) * Tad2(i+1,1) + 2 * 3.1416 * (dzo/2) * Utzt * Tpd2(i+1,1) + 2 * 3.1416 * hf * Uf1 * Tf(i+1,1)/(Uf1 * (dw/2) * ft(fta,1) + 2 * hf) + Wfto) / (Cm * rouzt * Qm * 0.001);
    Tad2(i,1) = Tau2(i,1);
    fta = fta + 1;
end
ftb = 6100;
for i = 2164:-1:1979
    Tau2(i,1) = ((Cm * rouzg * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Uttg - (2 * 3.1416 * hf * Uf1)/(Uf1 * (dw/2) * ft(ftb,1) + 2 * hf)) * Tad2(i+1,1) + 2 * 3.1416 * (dpo/2) * Uttg * Tpd2(i+1,1) + 2 * 3.1416 * hf * Uf1 * Tf(i+1,1)/(Uf1 * (dw/2) * ft(ftb,1) + 2 * hf) + Wfo) / (Cm * rouzg * Qm * 0.001);
    Tad2(i,1) = Tau2(i,1);
    ftb = ftb + 2;
end
ftc = 6300;
for i = 1978:-1:1773
    Tau2(i,1) = ((Cm * routg * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Uttg - (2 * 3.1416 * hf * Uf1)/(Uf1 * (jshpi/2) * ft(ftc,1) + 2 * hf)) * Tad2(i+1,1) + 2 * 3.1416 * (dpo/2) * Uttg * Tpd2(i+1,1) + 2 * 3.1416 * hf * Uf1 * Tf(i+1,1)/(Uf1 * (jshpi/2) * ft(ftc,1) + 2 * hf) + Wfpo) / (Cm * routg * Qm * 0.001);
    Tad2(i,1) = Tau2(i,1);
    ftc = ftc + 2;
end
for i = 1772:-1:1
    Tau2(i,1) = ((Cm * rougsh * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Utgsh - 2 * 3.1416 * (dgshi/2) * Ue) * Tad2(i+1,1) + 2 * 3.1416 * (dpo/2) * Utgsh * Tpd2(i+1,1) + 2 * 3.1416 * (dgshi/2) * Ue * (273.15 + Tspring(1,i+1)) + Wfo) / (Cm * rougsh * Qm * 0.001);
    Tad2(i,1) = Tau2(i,1);
end
figure3 = plot(Tpd2(1:2224,1),0:1:2223, 'Linewidth',2);
hold on
figure4 = plot(Tau2(1:2224,1),0:1:2223, 'Linewidth',2);
hold off
set(gca,'YDir','reverse'); 
fzgzt = 0.02186;
fzg = 0.03956;
fzt = 0.06391;
fgsh = 0.02300;
fazg = 0.07892;
fazt = 0.12782;
Pa1 = zeros(m,n);
P1 = zeros(m,n);
Pa1(1,1) = P0;
for i = 2:1773
    Pa1(i,1) = Pa1(i-1,1) + 2 * fgsh * vagsh^2 * rougsh / (dgshi - dpo^2 / dgshi) + rougsh * 9.81;
end
for i = 1774:1793
    Pa1(i,1) = Pa1(i-1,1) + 2 * fzg * vatg^2 * routg / (jshpi - dpo^2 / jshpi) + routg * 9.81;
end
for i = 1794:1979
    Pa1(i,1) = Pa1(i-1,1) + 2 * fzg * vatg^2 * routg / (jshpi - dpo^2 / jshpi) + (DH(i,1) - DH(i-1,1)) * routg * 9.81;
end
for i = 1980:2164
    Pa1(i,1) = Pa1(i-1,1) + 2 * fazg * vazg^2 * routg / (dw - dpo^2 / dw) + (DH(i,1) - DH(i-1,1)) * routg * 9.81;
end
for i = 2165:2224
    Pa1(i,1) = Pa1(i-1,1) + 2 * fazt * vazt^2 * rouzt / (dw - dzo^2 / dw) + (DH(i,1) - DH(i-1,1)) * rouzt * 9.81;
end
P1(2224,1) = Pa1(2224,1);
for i = 2223:-1:2165
    P1(i,1) = P1(i+1,1) - (DH(i+1,1) - DH(i,1)) * roum * 9.81 + 2 * fzgzt * vpzt^2 * roum / dzi;
end
for i = 2164:-1:1
    P1(i,1) = P1(i+1,1) - (DH(i+1,1) - DH(i,1)) * roum * 9.81 + 2 * fzgzt * vpzg^2 * roum / dpi;
end
figure55 = plot(Pa1(1:2224,1),0:1:2223, 'Linewidth',2);
hold on
figure56 = plot(P1(1:2224,1),0:1:2223, 'Linewidth',2);
hold off
set(gca,'YDir','reverse'); 
m = 2500;
n = 2;
roujw = zeros(m,n);
Tgsh = zeros(m,n);
Pgsh = zeros(m,n);
Tg = zeros(m,n);
Pg = zeros(m,n);
Tg(1252,1) = 273.15 + 15;
Pg(1252,1) = 12.6618;
for i = 1253:2180
    Tg(i,1) = Tg(i-1,1) + 0.005;
end
for i = 1253:2180
    Pg(i,1) = Pg(i-1,1) + 0.0032;
end
gamag = 0.5548; 
roukq = 1.293; 
Tc = 190.56; 
pc = 4.54; 
T0 = 293; 
p0 = 0.101;
for i = 1252:2180
    Z0 = 1.0;
    e = 1.0;
    Tgsh(i,1) = Tg(i,1) / Tc;
    Pgsh(i,1) = Pg(i,1) / pc / 1000000;
        while e > 0.001
            Z1 = 1 + (0.31506 - 1.0467 / Tgsh(i,1) - 0.5783 / Tgsh(i,1)^3) * 0.27 * Pgsh(i,1) / Tgsh(i,1) / Z0 + (0.5353 - 0.6127 / Tgsh(i,1) + 0.6185 / Tgsh(i,1)^3) * (0.27 * Pgsh(i,1) / Tgsh(i,1) / Z0)^2;
            e = abs(Z1 - Z0);
            Z0 = Z1;
        end
    roujw(i,1) = gamag * roukq * Pg(i,1) * T0 / (Z1 * Tg(i,1) * p0);
end
mm = 1000;
nn = 2;
aT = zeros(mm,nn);
for i = 1:300
Csalt = 7;
Pdc = 30.1 - 0.1 * i; 
A1 = 23; 
A2 = 24;
A3 = 25;
Te1 = 247.268 + 3.7167 * log(A1 - Csalt) + 0.0793175 * (log(A1 - Csalt))^3 + log(Pdc) * (9.57275 - 0.547938 * log(A1 - Csalt) + 0.104963 * (log(A1 - Csalt))^3) + (log(Pdc))^3 * (-0.118983 + 0.0123896 * log(A1 - Csalt) - 0.00260223 * (log(A1 - Csalt))^3) + (log(Pdc))^5 * (0.00388941 - 0.0000814427 * log(A1 - Csalt) + 0.0000307206 * (log(A1 - Csalt))^3);
Te2 = 247.268 + 3.7167 * log(A2 - Csalt) + 0.0793175 * (log(A2 - Csalt))^3 + log(Pdc) * (9.57275 - 0.547938 * log(A2 - Csalt) + 0.104963 * (log(A2 - Csalt))^3) + (log(Pdc))^3 * (-0.118983 + 0.0123896 * log(A2 - Csalt) - 0.00260223 * (log(A2 - Csalt))^3) + (log(Pdc))^5 * (0.00388941 - 0.0000814427 * log(A2 - Csalt) + 0.0000307206 * (log(A2 - Csalt))^3);
Te3 = 247.268 + 3.7167 * log(A3 - Csalt) + 0.0793175 * (log(A3 - Csalt))^3 + log(Pdc) * (9.57275 - 0.547938 * log(A3 - Csalt) + 0.104963 * (log(A3 - Csalt))^3) + (log(Pdc))^3 * (-0.118983 + 0.0123896 * log(A3 - Csalt) - 0.00260223 * (log(A3 - Csalt))^3) + (log(Pdc))^5 * (0.00388941 - 0.0000814427 * log(A3 - Csalt) + 0.0000307206 * (log(A3 - Csalt))^3);
aT(i,1) = Te3;
end
Peq = exp((T - 247.268 - 3.7167 * log(26 - X) - 0.0793175 * (log(26 - X))^3)/(9.57275 - 0.547938 * log(26 - X) + 0.104963 * (log(26 - X))^3));
aTT = zeros(mm,nn);
for i = 1:100
X = 0.05; 
Pannu = 16.6 - 0.1 * i;
AA1 = 12.6223 - 60.66 * X + 1078.90 * X^2 -11080.07 * X^3 + 61534.87 * X^4 - 185885.18 * X^5 + 231861.14 * X^6;
BB1 = -2.0780 + 32.43 * X - 740.52 * X^2 + 8506.69 * X^3 - 53994.43 * X^4 + 175167.33 * X^5 - 216507.56 * X^6;
CC1 = 0.3418 - 5.51 * X + 154.32 * X^2 - 1985.04 * X^3 + 13855.28 * X^4 - 46685.56 * X^5 + 58554.43 * X^6;
Teq = AA1 * log(Pannu) + BB1 * (log(Pannu))^2 + CC1 * (log(Pannu))^3;
aTT(i,1) = Teq;
end
n1 = 0.8; 
n2 = 0.6;
n3 = 0.5;
n4 = 0.4;
K = 20; 
dbit = 0.2159; 
Cb = 0.95; 
dpz = 0.7937; 
count = 5;
dne = sqrt(5 * dpz^2); 
detpb = 0.081 * roum * 0.001 * Qm^2 / (Cb^2 * dne^4); 
detpf = 4 * K * 0.01 * ((3 * n1 + 1)/(4 * n1))^n1 * (8 * vpzg / dpi)^n1 / dpi; 
detpt = 4 * K * 0.01 * ((3 * n1 + 1)/(4 * n1))^n1 * (8 * vpzt / dzi)^n1 / dzi; 
detpp = detpf * Lpzg + detpt * Lpzt;
detpat = 4 * Lpzt * miux * 0.01 * (12 * vazt * (2 * n1 + 1) / (dw - dzo) / 3 * n1)^n1 / (dw - dzo);
detpay = 4 * (Hshp - Lpzt) * miux * 0.01 * (12 * vazg * (2 * n2 + 1) / (dw - dpo) / 3 * n2)^n2 / (dw - dpo);
detpaj = 4 * (Hzj + Hzx) * miux * 0.01 * (12 * vatg * (2 * n2 + 1) / (jshpi - dpo) / 3 * n2)^n2 / (jshpi - dpo); 
detpag = 4 * Hsea * miux * 0.01 * (12 * vagsh * (2 * n2 + 1) / (dgshi - dpo) / 3 * n2)^n2 / (dgshi - dpo); 
detpa = detpat + detpay + detpaj + detpag;
Pi = zeros(m,n);
Pi(1,1) = Ps; 
for i = 2:2164
    Pi(i,1) = Pi(i-1,1) + (DH(i,1) - DH(i-1,1)) * roum * 9.81 - detpf;
end
for i = 2165:2224
    Pi(i,1) = Pi(i-1,1) + (DH(i,1) - DH(i-1,1)) * roum * 9.81 - detpt;
end
Pau = zeros(m,n);
Pad = zeros(m,n);
Pau(2224,1) = Pi(2224,1);
Pad(2224,1) = Pi(2224,1);
detych = 960; 
for i = 2223:-1:2165
    Pau(i,1) = Pad(i+1,1) - (DH(i+1,1) - DH(i,1)) * 9.81 * rouzt + detpat/Lpzt - detych;
    Pad(i,1) = Pau(i,1);
end
for i = 2164:-1:1979
    Pau(i,1) = Pad(i+1,1) - (DH(i+1,1) - DH(i,1)) * 9.81 * rouzg + detpay/(Hshp - Lpzt) - detych;
    Pad(i,1) = Pau(i,1);
end
for i = 1978:-1:1774
    Pau(i,1) = Pad(i+1,1) - (DH(i+1,1) - DH(i,1)) * 9.81 * routg + detpaj/(Hzj + Hzx) - detych;
    Pad(i,1) = Pau(i,1);
end
for i = 1773:-1:1
    Pau(i,1) = Pad(i+1,1) - (DH(i+1,1) - DH(i,1)) * 9.81 * rougsh + detpag/Hsea - detych;
    Pad(i,1) = Pau(i,1);
end
figure5 = plot(Pi(1:2224,1),0:1:2223, 'Linewidth',2);
hold on
figure6 = plot(Pau(1:2224,1),0:1:2223, 'Linewidth',2);
hold off
set(gca,'YDir','reverse'); 
Te = zeros(m,n); 
for i = 1:2224
    Te(i,1) = 9459 / (49.3185 - log(Pau(i,1)/1.15));
end
figure7 = plot(Te(1:2224,1),0:1:2223, 'Linewidth',2);
hold on
figure8 = plot(Tau(1:2224,1),0:1:2223, 'Linewidth',2);
hold off
set(gca,'YDir','reverse'); 
Tes = zeros(m,n); 
for i = 1:2224
    Tes(i,1) = 247.268+3.7167*log(26-3)+0.0793175*log(26-3)^3+log(Pau(i,1)/1000000)*(9.57275-0.547938*log(26-3)+0.104963*log(26-3)^3)+log(Pau(i,1)/1000000)^3*(-0.118983+0.0123896*log(26-3)-0.00260223*log(26-3)^3)+log(Pau(i,1)/1000000)^5*(0.00388941-0.0000814427*log(26-3)+0.0000307206*log(26-3)^3);
end
figure9 = plot(Tes(1:2224,1),0:1:2223, 'Linewidth',2);
hold on
figure10 = plot(Tau(1:2224,1),0:1:2223, 'Linewidth',2);
hold off
set(gca,'YDir','reverse'); 
Pes = zeros(m,n);
for i = 1:2224
    Pes(i,1) = 1000 * exp(35.33 - 7500/Tau(i,1));
end
figure11 = plot(Pes(1:2224,1),0:1:2223, 'Linewidth',2);
hold on
figure12 = plot(Pau(1:2224,1),0:1:2223, 'Linewidth',2);
hold off
set(gca,'YDir','reverse'); 
Fai = 0.40; 
Sh = 0.50; 
K0 = 30; 
rs = 0.002; 
Vtj = 4 * 3.1416 * (rs)^3 / 3; 
qxd = 1; 
Asyx0 = qxd * (3.1416)^0.33 * (6 * Sh * Vtj)^0.67; 
Dbit = 0.2159; 
Nc = ROP * (Dbit)^2 / (2400 * (2 * rs)^3); 
detNc = Nc / vagsh; 
Asyx = zeros(m,n);
Asyx(616,1) = Asyx0 * detNc;
for i = 615:-1:217
    Asyx(i,1) = Asyx(i+1,1) - Asyx0 * detNc / 400;
end
Asyx(1:216,1) = 0;
roujw = zeros(m,n);
Tgsh = zeros(m,n);
Pgsh = zeros(m,n);
gamag = 0.5548; 
roukq = 1.293; 
Tc = 190.56; 
pc = 4.54; 
T0 = 293; 
p0 = 0.101;
for i = 1:616
    Z0 = 1.0;
    e = 1.0;
    Tgsh(i,1) = Tau2(i,1) / Tc;
    Pgsh(i,1) = Pau(i,1) / pc / 1000000;
        while e > 0.001
            Z1 = 1 + (0.31506 - 1.0467 / Tgsh(i,1) - 0.5783 / Tgsh(i,1)^3) * 0.27 * Pgsh(i,1) / Tgsh(i,1) / Z0 + (0.5353 - 0.6127 / Tgsh(i,1) + 0.6185 / Tgsh(i,1)^3) * (0.27 * Pgsh(i,1) / Tgsh(i,1) / Z0)^2;
            e = abs(Z1 - Z0);
            Z0 = Z1;
        end
    roujw(i,1) = gamag * roukq * Pau(i,1) * T0 / (Z1 * Tau2(i,1) * p0) / 1000000;
end
Es = zeros(m,n);
Eg = zeros(m,n);
El = zeros(m,n);
Eh = zeros(m,n);
Es(1:616,1) = Cagsh;
Eh(616,1) = Cagsh / 5;
El(616,1) = 1 - Es(616,1);
Eg(616,1) = 0;
vas = vagsh - vrs;
vah = vagsh - vrs; 
val = zeros(m,n);
val(616,1) = vagsh;
vag = zeros(m,n);
vag(616,1) = vagsh;
roug = zeros(m,n); 
kd = zeros(m,n);
mh = zeros(m,n);
mg = zeros(m,n);
mg(616,1) = 0;
mw = zeros(m,n);
Ajw = zeros(m,n);
mgcount = zeros(m,n); 
detH = zeros(m,n);
Qh = zeros(m,n);
detTgsh = zeros(m,n);
Taug = zeros(m,n);
Taug(616,1) = Tau2(616,1);
Paug(1,1) = Pau(1,1);
for i = 615:-1:217
    kd(i,1) = 124000 * 3.5 * exp(-9417.85/Tau2(i,1));
    mh(i,1) = kd(i,1) * Mh * 0.001 * Asyx(i,1) * (Pes(i,1) - Pau(i,1)) / vagsh; 
    mg(i,1) = Mg * mh(i,1) / Mh;
    mw(i,1) = Mw * Nh * mh(i,1) / Mh;
    detH(i,1) = 94 * (46120 - 132.68 * Tau2(i,1)); 
    Qh(i,1) = mh(i,1) * detH(i,1); 
    detTgsh(i,1) = Qh(i,1) / Cm / roux / (3.1416 * (dgshi^2 - dpo^2)/4) + detTgsh(i+1,1);
    Taug(i,1) = ((Cm * rougsh * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Utgsh - 2 * 3.1416 * (dgshi/2) * Ue) * Tau2(i+1,1) + 2 * 3.1416 * (dpo/2) * Utgsh * Tpd2(i+1,1) + 2 * 3.1416 * (dgshi/2) * Ue * (273.15 + Tspring(1,i+1)) + Wfo) / (Cm * rougsh * Qm * 0.001) - detTgsh(i,1);
    mgcount(i,1) = mg(i,1) + mgcount(i+1,1);
    Ajw(i,1) = mgcount(i,1) / roujw(i,1);
    Eg(i,1) = Ajw(i,1) / Aagsh;
    El(i,1) = 1 - Eg(i,1) - Es(i,1);
end
for i = 216:-1:1
    Eg(i,1) = mgcount(217,1) / roujw(i,1) / Aagsh;
    El(i,1) = 1 - Eg(i,1) - Es(i,1);
    Taug(i,1) = ((Cm * rougsh * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Utgsh - 2 * 3.1416 * (dgshi/2) * Ue) * Taug(i+1,1) + 2 * 3.1416 * (dpo/2) * Utgsh * Tpd2(i+1,1) + 2 * 3.1416 * (dgshi/2) * Ue * (273.15 + Tspring(1,i+1)) + Wfo) / (Cm * rougsh * Qm * 0.001);
end
figure13 = plot(Tau2(1:615,1),0:1:614, 'Linewidth',2);
hold on
figure14 = plot(Taug(1:615,1),0:1:614, 'Linewidth',2);
hold off
set(gca,'YDir','reverse'); 
Taug2 = zeros(m,n);
for i = 615:-1:217
    kd(i,1) = 124000 * 4.5 * exp(-9417.85/Tau2(i,1));
    mh(i,1) = kd(i,1) * Mh * 0.001 * Asyx(i,1) * (Pes(i,1) - Pau(i,1)) / vagsh; 
    mg(i,1) = Mg * mh(i,1) / Mh;
    mw(i,1) = Mw * Nh * mh(i,1) / Mh;
    detH(i,1) = 94 * (46120 - 132.68 * Tau2(i,1)); 
    Qh(i,1) = mh(i,1) * detH(i,1); 
    detTgsh(i,1) = Qh(i,1) / Cm / roux / (3.1416 * (dgshi^2 - dpo^2)/4) + detTgsh(i+1,1);
    Taug2(i,1) = ((Cm * rougsh * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Utgsh - 2 * 3.1416 * (dgshi/2) * Ue) * Tau2(i+1,1) + 2 * 3.1416 * (dpo/2) * Utgsh * Tpd2(i+1,1) + 2 * 3.1416 * (dgshi/2) * Ue * (273.15 + Tspring(1,i+1)) + Wfo) / (Cm * rougsh * Qm * 0.001) - detTgsh(i,1);
    mgcount(i,1) = mg(i,1) + mgcount(i+1,1);
    Ajw(i,1) = mgcount(i,1) / roujw(i,1);
    Eg(i,1) = Ajw(i,1) / Aagsh;
    El(i,1) = 1 - Eg(i,1) - Es(i,1);
end
for i = 216:-1:1
    Eg(i,1) = mgcount(217,1) / roujw(i,1) / Aagsh;
    El(i,1) = 1 - Eg(i,1) - Es(i,1);
    Taug2(i,1) = ((Cm * rougsh * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Utgsh - 2 * 3.1416 * (dgshi/2) * Ue) * Taug2(i+1,1) + 2 * 3.1416 * (dpo/2) * Utgsh * Tpd2(i+1,1) + 2 * 3.1416 * (dgshi/2) * Ue * (273.15 + Tspring(1,i+1)) + Wfo) / (Cm * rougsh * Qm * 0.001);
end
Taug3 = zeros(m,n);
for i = 615:-1:217
    kd(i,1) = 124000 * 5 * exp(-9417.85/Tau2(i,1));
    mh(i,1) = kd(i,1) * Mh * 0.001 * Asyx(i,1) * (Pes(i,1) - Pau(i,1)) / vagsh; 
    mg(i,1) = Mg * mh(i,1) / Mh;
    mw(i,1) = Mw * Nh * mh(i,1) / Mh;
    detH(i,1) = 94 * (46120 - 132.68 * Tau2(i,1)); 
    Qh(i,1) = mh(i,1) * detH(i,1); 
    detTgsh(i,1) = Qh(i,1) / Cm / roux / (3.1416 * (dgshi^2 - dpo^2)/4) + detTgsh(i+1,1);
    Taug3(i,1) = ((Cm * rougsh * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Utgsh - 2 * 3.1416 * (dgshi/2) * Ue) * Tau2(i+1,1) + 2 * 3.1416 * (dpo/2) * Utgsh * Tpd2(i+1,1) + 2 * 3.1416 * (dgshi/2) * Ue * (273.15 + Tspring(1,i+1)) + Wfo) / (Cm * rougsh * Qm * 0.001) - detTgsh(i,1);
    mgcount(i,1) = mg(i,1) + mgcount(i+1,1);
    Ajw(i,1) = mgcount(i,1) / roujw(i,1);
    Eg(i,1) = Ajw(i,1) / Aagsh;
    El(i,1) = 1 - Eg(i,1) - Es(i,1);
end
for i = 216:-1:1
    Eg(i,1) = mgcount(217,1) / roujw(i,1) / Aagsh;
    El(i,1) = 1 - Eg(i,1) - Es(i,1);
    Taug3(i,1) = ((Cm * rougsh * Qm * 0.001 - 2 * 3.1416 * (dpo/2) * Utgsh - 2 * 3.1416 * (dgshi/2) * Ue) * Taug3(i+1,1) + 2 * 3.1416 * (dpo/2) * Utgsh * Tpd2(i+1,1) + 2 * 3.1416 * (dgshi/2) * Ue * (273.15 + Tspring(1,i+1)) + Wfo) / (Cm * rougsh * Qm * 0.001);
end
figure33 = plot(Tau2(1:615,1),0:1:614, 'Linewidth',2);
hold on
figure34 = plot(Taug(1:615,1),0:1:614, 'Linewidth',2);
hold on
figure35 = plot(Taug2(1:615,1),0:1:614, 'Linewidth',2);
hold on
figure36 = plot(Taug3(1:615,1),0:1:614, 'Linewidth',2);
legend('location','east','初始','2h','5h','10h');
hold off
set(gca,'YDir','reverse'); 
params = getUserInputs();
def = defineFixedParams();
Z = params.H:-params.hs:0; 
Nz = length(Z);
Tf = zeros(1,Nz);  
P = zeros(1,Nz);  
rho_g = zeros(1,Nz);
rho_w = zeros(1,Nz);
v = zeros(1,Nz);
Eg = zeros(1,Nz);
Ew = zeros(1,Nz);
Tf(1) = params.Tg;
P(1) = params.Pg * 1e6; 
for i = 2:Nz
    z = Z(i);
    dz = params.hs;
    Tf(i) = calcTemperature(z, Tf(i-1), P(i-1), v(i-1), params, def);
    P(i) = calcPressure(z, Tf(i), P(i-1), v(i-1), params, def);
    [rho_g(i), rho_w(i), Eg(i), Ew(i), v(i)] = calcFlowProps(z, Tf(i), P(i), params, def);
end
plotResults(Z, Tf, P, rho_g, rho_w, v, Eg, Ew);
saveResults(Z, Tf, P, rho_g, rho_w, v, Eg, Ew);
function params = getUserInputs()
    prompt = {'水深Hw (m)', '井深H (m)', '测试管柱内径rti (m)', '测试管柱外径rto (m)',...
              '隔水管内径rci (m)', '隔水管外径rco (m)', '井眼半径rw (m)', ...
              '时间步长ts (s)', '井深步长hs (m)', '气相产量Qg (m3/d)', ...
              '液相产量Qw (m3/d)', '气相密度ρg (kg/m3)', '液相密度ρw (kg/m3)', ...
              '气液界面张力σ (N/m)', '气层温度Tg (K)', '气层压力Pg (MPa)', ...
              '泥线温度Tm (K)', '海面温度Ts0 (K)', '摩阻系数f', '地温梯度G (K/m)', ...
              '气相初始粘度μg (Pa·s)', '液相初始粘度μw (Pa·s)'};
    dlg_title = '输入深水气井参数';
    num_lines = 1;
    defaultans = {'1500', '3000', '0.127', '0.1397', '0.2286', '0.2413', '0.1', ...
                  '1', '10', '200000', '100', '50', '1000', '0.07', '338', '33', ...
                  '277', '293', '0.02', '0.03', '1.1e-5', '5e-4'};
    answer = inputdlg(prompt, dlg_title, num_lines, defaultans);
    fields = {'Hw','H','rti','rto','rci','rco','rw','ts','hs','Qg','Qw',...
              'rho_g','rho_w','sigma','Tg','Pg','Tm','Ts0','f','G','mu_g','mu_w'};
    for i = 1:length(fields)
        params.(fields{i}) = str2double(answer{i});
    end
end
function def = defineFixedParams()
    def.kt = 43.75;
    def.kc = 43.75;
    def.kf = 2.5;
    def.kg = 0.032;
    def.Mw = 0.018;
    def.Mg = 0.016;
    def.Mh = 0.12;
    def.Cg = 2220;
    def.Cw = 4180;
    def.e = 0.0002;  
    def.TD = 1.5;
    def.hs = 5; 
end
function Tf_next = calcTemperature(z, Tf_prev, P_prev, v_prev, params, def)
    if z > params.Hw
        Tfor = params.Tm + params.G*(z - params.Hw);
        hi = 0.023*(calcRe(params, def, v_prev)^0.8)*(calcPr(params, def)^0.33);
        Ut1 = params.rto/params.rti/hi + params.rto*log(params.rto/params.rti)/def.kt + params.rto/params.rw/def.kf;
        A = (def.kt + params.rto*Ut1*def.TD)/(2*pi*params.rto*Ut1*def.kt);
        Zg = 1;
        Jr = -Tf_prev/def.Cg/Zg/params.rho_g;
        Cm = params.Qg*params.rho_g*def.Cg/(params.Qg+params.Qw) + ...
             params.Qw*params.rho_w*def.Cw/(params.Qg+params.Qw);
        dTf_dz = 1/params.rho_g/Cm*(1/A*(Tf_prev - Tfor)) + Jr*(0) + 1/Cm*(9.81 - v_prev*(0));
    else
        Tsea = calcSeaTemp(z, params);
        hi = 0.023*(calcRe(params, def, v_prev)^0.8)*(calcPr(params, def)^0.33);
        Ut2 = params.rto/params.rti/hi + params.rto*log(params.rto/params.rti)/def.kt + ...
              params.rto*log(params.rco/params.rci)/def.kc + params.rto/params.rco/def.hs;
        B = 1/(2*pi*params.rto*Ut2);
        Zg = 1;
        Jr = -Tf_prev/def.Cg/Zg/params.rho_g;
        Cm = params.Qg*params.rho_g*def.Cg/(params.Qg+params.Qw) + ...
             params.Qw*params.rho_w*def.Cw/(params.Qg+params.Qw);
        dTf_dz = 1/params.rho_g/Cm*(1/B*(Tf_prev - Tsea)) + Jr*(0) + 1/Cm*(9.81 - v_prev*(0));
    end
    Tf_next = Tf_prev - dTf_dz*params.hs;
end
function P_next = calcPressure(z, T, P_prev, v_prev, params, def)
    rho_m = params.rho_g*0.99 + params.rho_w*0.01;
    f = calcFrictionFactor(params, def, v_prev);
    dP_dz = rho_m*9.81 + f*rho_m*v_prev^2/(4*params.rti);
    P_next = P_prev - dP_dz*params.hs;
end
function [rho_g, rho_w, Eg, Ew, v] = calcFlowProps(z, T, P, params, def)
    Zg = 1;
    R = 8.314;
    rho_g = P*params.Mg/(Zg*R*T);
    rho_w = params.rho_w;
    Qg_s = params.Qg / 86400;
    Qw_s = params.Qw / 86400;
    A = pi * params.rti^2;
    v = (Qg_s + Qw_s) / A;
    Eg = Qg_s / (Qg_s + Qw_s);
    Ew = Qw_s / (Qg_s + Qw_s);
end
function Tsea = calcSeaTemp(hsea, params)
    if hsea <= 200
        Tsea = (params.Ts0 - 273.15)*(200 - hsea)/100 + 13.7*(hsea - 100)/100 + 273.15;
    else
        Tsea = 37.09 / (1 + exp((hsea + 130.14)/402.73)) - 270.84;
    end
end
function f = calcFrictionFactor(params, def, v)
    Re = calcRe(params, def, v);
    term = 0.269*def.e/(2*params.rti);
    f = (-1.737*log(term - 2.185/Re*log(term + 14.5/Re)))^-2;
end
function Re = calcRe(params, def, v)
    Re = params.rho_g*2*params.rti*v/params.mu_g;
end
function Pr = calcPr(params, def)
    Pr = params.mu_g*def.Cg/def.kg;
end
function plotResults(Z, Tf, P, rho_g, rho_w, v, Eg, Ew)
    figure;
    subplot(2,2,1);
    plot(Tf, Z); set(gca,'YDir','reverse');
    xlabel('温度 (K)'); ylabel('井深 (m)'); title('温度分布');
    subplot(2,2,2);
    plot(P/1e6, Z); set(gca,'YDir','reverse');
    xlabel('压力 (MPa)'); ylabel('井深 (m)'); title('压力分布');
    subplot(2,2,3);
    plot(v, Z); set(gca,'YDir','reverse');
    xlabel('流速 (m/s)'); ylabel('井深 (m)'); title('流速分布');
    subplot(2,2,4);
    plot(Eg, Z); hold on; plot(Ew, Z); set(gca,'YDir','reverse');
    xlabel('体积分数'); ylabel('井深 (m)'); legend('气相','液相'); title('气液体积分数');
end
function saveResults(Z, Tf, P, rho_g, rho_w, v, Eg, Ew)
    T = table(Z', Tf', P'/1e6, rho_g', rho_w', v', Eg', Ew', ...
        'VariableNames', {'Depth_m','Temp_K','Pressure_MPa','Rho_g','Rho_w','Velocity','Eg','Ew'});
    writetable(T, 'deepwell_results.csv');
    disp('结果已保存到 deepwell_results.csv');
end

function hydrate_model_version1()
    
    g = 9.81;
    pi_val = pi;
    rti_init = 0.045;
    rhoh = 900;
    N = 100;
    depth = linspace(0, 3000, N);
    dz = depth(2) - depth(1);
    Tf = linspace(282, 289, N);
    pf = linspace(6e6, 2.5e7, N);
    rh_total = zeros(1, N);
    delta_h = zeros(1, N);

    k1 = 2.608e16;
    k2 = 13600;
    Mh = 0.119; Mg = 0.016;
    sigma = 0.07;

    v = 0.6;
    rho_g = 25;
    rho_w = 980;
    mu_g = 1.2e-5;
    mu_w = 1e-3;
    Qg = 0.15;
    Qw = 0.12;

    for i = 1:N
        rti = rti_init;
        T = Tf(i);
        P = pf(i);

        Te = 8533.8 / (38.98 - log(P / 1000));
        Tsub = Te - T;

        if Tsub <= 0
            rh1 = 0;
            rh2 = 0;
        else
            Af = 2 * pi_val * rti;
            dm = sqrt(0.0091 * 2 * sigma * rti / (rho_g * v^2));
            We = 2 * rho_g * v^2 * rti / sigma;
            Fr = v / sqrt(2 * g * rti);
            Rew = 2 * rho_w * v * rti / mu_w;
            Reg = 2 * rho_g * v * rti / mu_g;
            M = 0.03 * (We^1.8) * (Fr^-0.92) * (Rew^0.7) * (Reg^-1.24) * (rho_w/rho_g)^0.38 * (mu_w/mu_g)^0.97;
            F = M / (1 + M);
            Ad = 2.69 * pi_val * rti^2 / dm * Qw / (Qg + Qw) * F;

            rh1 = Af * k1 * Mh / Mg * exp(-k2 / T) * Tsub;
            rh2 = Ad * k1 * Mh / Mg * exp(-k2 / T) * Tsub;
        end

        E1 = 0.5 + 0.05 * Tsub * (Tsub > 0);
        E2 = 0.2 + 0.05 * Tsub * (Tsub > 0);
        rhd = rh1 * E1 + rh2 * E2;

        re = sqrt(rti^2 - rhd * dz / (pi_val * rhoh));
        delta_h(i) = rti - re;
        rh_total(i) = rhd;
    end

    figure;
    plot(depth, rh_total, 'b', depth, delta_h, 'r');
    legend('Hydrate Deposition Rate', 'Hydrate Layer Thickness');
    xlabel('Depth (m)');
    ylabel('Value');
    title('Hydrate Deposition and Layer Thickness');

end


function hydrate_deposition_results = calculate_hydrate_deposition(temp_pressure_results, parameters)
    depth = temp_pressure_results.depth;
    Tf = temp_pressure_results.temperature;
    pf = temp_pressure_results.pressure;
    rho_g = temp_pressure_results.rho_g;
    rho_w = temp_pressure_results.rho_w;
    mu_g = temp_pressure_results.mu_g;
    mu_w = temp_pressure_results.mu_w;
    v = temp_pressure_results.v;
    Qg = parameters.Qg;
    Qw = parameters.Qw;
    rti = parameters.rti;
    sigma = parameters.sigma;
    Mh = parameters.Mh;
    Mg = parameters.Mg;
    g = 9.81;
    dz = parameters.hs;
    rho_h = 930; 
    N = length(depth);
    rh1 = zeros(N,1);
    rh2 = zeros(N,1);
    rhd = zeros(N,1);
    E1 = zeros(N,1);
    E2 = zeros(N,1);
    delta_h = zeros(N,1);
    Te = zeros(N,1);
    Tsub = zeros(N,1);
    re = zeros(N,1);
    k1 = 2.608e16;
    k2 = 13600;
    rti_current = rti;
    re(1) = rti;
    for i = 1:N
        Te(i) = 8533.8 / (38.98 - log(pf(i)/1000));
        Tsub(i) = Te(i) - Tf(i);
        if Tsub(i) <= 0
            continue; 
        end
        Af = 2*pi*rti_current;
        dm = sqrt(0.0091*2*sigma*rti_current/(rho_g(i)*v(i)^2));
        We = 2*rho_g(i)*v(i)^2*rti_current/sigma;
        Fr = v(i)/sqrt(2*g*rti_current);
        Rew = 2*rho_w(i)*v(i)*rti_current/mu_w(i);
        Reg = 2*rho_g(i)*v(i)*rti_current/mu_g(i);
        M = 0.03*(We^1.8)*(Fr^-0.92)*(Rew^0.7)*(Reg^-1.24)*(rho_w(i)/rho_g(i))^0.38*(mu_w(i)/mu_g(i))^0.97;
        F = M/(1+M);
        Ad = 2.69*pi*rti_current^2/dm*Qw/(Qg+Qw)*F;
        As = Af + Ad;
        u = 1;
        rh1(i) = u*Af*k1*Mh/Mg*exp(-k2/Tf(i))*Tsub(i);
        rh2(i) = u*Ad*k1*Mh/Mg*exp(-k2/Tf(i))*Tsub(i);
        E1(i) = 0.5 + Tsub(i)*0.05*(Tsub(i)>0);
        E2(i) = 0.2 + Tsub(i)*0.05*(Tsub(i)>0);
        rhd(i) = rh1(i)*E1(i) + rh2(i)*E2(i);
        if i > 1
            rti_current = re(i-1) - rhd(i-1)*parameters.ts/(2*pi*re(i-1)*rho_h);
        end
        re(i) = rti_current;
        delta_h(i) = rti - re(i);
    end
    hydrate_deposition_results.depth = depth;
    hydrate_deposition_results.rh1 = rh1;
    hydrate_deposition_results.rh2 = rh2;
    hydrate_deposition_results.E1 = E1;
    hydrate_deposition_results.E2 = E2;
    hydrate_deposition_results.rhd = rhd;
    hydrate_deposition_results.delta_h = delta_h;
    hydrate_deposition_results.re = re;
end
function plot_hydrate_results(hydrate_results)
    figure;
    subplot(1,2,1);
    plot(hydrate_results.rhd, hydrate_results.depth);
    set(gca,'YDir','reverse');
    xlabel('水合物沉积速率 rhd (kg/m^2/s)');
    ylabel('井深 (m)');
    title('水合物沉积速率分布');
    subplot(1,2,2);
    plot(hydrate_results.delta_h, hydrate_results.depth);
    set(gca,'YDir','reverse');
    xlabel('水合物沉积层厚度 δ_h (m)');
    ylabel('井深 (m)');
    title('水合物沉积层厚度分布');
end

function hydrate_model_version2()
    
    g = 9.81;
    pi_val = pi;
    rti_init = 0.05;
    rhoh = 900;
    depth = linspace(0, 3000, 100);
    dz = depth(2) - depth(1);
    Tf = linspace(280, 290, 100); 
    pf = linspace(5e6, 2e7, 100);
    rh = zeros(size(depth));
    delta_h = zeros(size(depth));
    k1 = 2.608e16;
    k2 = 13600;
    Mh = 0.119; Mg = 0.016;
    sigma = 0.07;

    for i = 1:length(depth)
        rti = rti_init;
        Tf_i = Tf(i);
        pf_i = pf(i);

        Te = 8533.8 / (38.98 - log(pf_i / 1000));
        Tsub = Te - Tf_i;
        if Tsub <= 0
            rh1 = 0;
            rh2 = 0;
        else
            v = 0.5;
            rho_g = 30;
            rho_w = 1000;
            mu_g = 1e-5;
            mu_w = 1e-3;
            Qg = 0.2;
            Qw = 0.1;

            Af = 2 * pi_val * rti;
            dm = sqrt(0.0091 * 2 * sigma * rti / (rho_g * v^2));
            We = 2 * rho_g * v^2 * rti / sigma;
            Fr = v / sqrt(2 * g * rti);
            Rew = 2 * rho_w * v * rti / mu_w;
            Reg = 2 * rho_g * v * rti / mu_g;

            M = 0.03 * (We^1.8) * (Fr^-0.92) * (Rew^0.7) * (Reg^-1.24) * (rho_w/rho_g)^0.38 * (mu_w/mu_g)^0.97;
            F = M / (1 + M);
            Ad = 2.69 * pi_val * rti^2 / dm * Qw / (Qg + Qw) * F;

            rh1 = Af * k1 * Mh / Mg * exp(-k2 / Tf_i) * Tsub;
            rh2 = Ad * k1 * Mh / Mg * exp(-k2 / Tf_i) * Tsub;
        end

        E1 = 0.5 + 0.05 * Tsub * (Tsub > 0);
        E2 = 0.2 + 0.05 * Tsub * (Tsub > 0);
        rhd = rh1 * E1 + rh2 * E2;
        re = sqrt(rti^2 - rhd * dz / (pi_val * rhoh));
        delta_h(i) = rti - re;
        rh(i) = rhd;
    end

    figure;
    subplot(2,1,1);
    plot(depth, rh);
    xlabel('Depth (m)');
    ylabel('Hydrate Deposition Rate (kg/m^2/s)');
    title('Hydrate Deposition Rate vs Depth');

    subplot(2,1,2);
    plot(depth, delta_h);
    xlabel('Depth (m)');
    ylabel('Hydrate Layer Thickness (m)');
    title('Hydrate Layer Thickness vs Depth');

end



