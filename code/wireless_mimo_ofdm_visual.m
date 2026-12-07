


rng(20261026,'twister');


scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end
outDir = fullfile(scriptDir,'figures');
if ~exist(outDir,'dir')
    [mkdirOK,mkdirMsg] = mkdir(outDir);
    if ~mkdirOK
        error('Unable to create image output content：%s\n%s',outDir,mkdirMsg);
    end
end

Nfft = 64; Ncp = 16; Nt = 2; Nr = 2;
Ntap = 6; NdataOFDM = 6; Nframe = 60;
EbN0dB = 0:2:24;

%% 1. Monte Carlo BER
berSISO = zeros(size(EbN0dB));
berZF = zeros(size(EbN0dB));
berMMSE = zeros(size(EbN0dB));

for k = 1:length(EbN0dB)
    fprintf('Eb/N0 = %2d dB\n',EbN0dB(k));
    berSISO(k) = mimo_ofdm_ber(EbN0dB(k),1,1,'MMSE', ...
        Nfft,Ncp,Ntap,NdataOFDM,Nframe);
    berZF(k) = mimo_ofdm_ber(EbN0dB(k),2,2,'ZF', ...
        Nfft,Ncp,Ntap,NdataOFDM,Nframe);
    berMMSE(k) = mimo_ofdm_ber(EbN0dB(k),2,2,'MMSE', ...
        Nfft,Ncp,Ntap,NdataOFDM,Nframe);
end

%% 2. generate visual frame
demoSNR = 12;
demo = simulate_frame(demoSNR,2,2,Nfft,Ncp,Ntap,NdataOFDM);


%% fig1：time domain send&recieve
f = figure('Color','w','Position',[100 100 1200 700]);
nshow = min(220,length(demo.txTime));
subplot(2,1,1);
plot(0:nshow-1,real(demo.txTime(1:nshow,1)),'b','LineWidth',1);
grid on; xlabel('Sample index'); ylabel('Amplitude');
title('Transmitter: real part of TX antenna 1 OFDM waveform');
xline(Ncp,'r--','CP boundary');

subplot(2,1,2);
plot(0:nshow-1,real(demo.rxTime(1:nshow,1)),'k','LineWidth',1);
grid on; xlabel('Sample index'); ylabel('Amplitude');
title(sprintf('Channel output: real part at RX antenna 1, E_b/N_0 = %d dB',demoSNR));
xline(Ncp,'r--','CP boundary');
saveas(f,fullfile(outDir,'02_tx_rx_waveform.png'));
close(f);

%% fig2：2x2 MIMO multipath impulse responce
f = figure('Color','w','Position',[100 100 1100 700]);
for r = 1:Nr
    for t = 1:Nt
        subplot(Nr,Nt,(r-1)*Nt+t);
        stem(0:Ntap-1,abs(squeeze(demo.hTime(r,t,:))), ...
            'filled','LineWidth',1.2);
        grid on; xlabel('Path delay'); ylabel('|h|');
        title(sprintf('Channel h_{%d%d}: TX%d -> RX%d',r,t,t,r));
    end
end
sgtitle('Frequency-selective Rayleigh channel impulse responses');
saveas(f,fullfile(outDir,'03_channel_impulse_response.png'));
close(f);

%% fig3：channel frequency responce
f = figure('Color','w','Position',[100 100 1100 700]);
for r = 1:Nr
    for t = 1:Nt
        subplot(Nr,Nt,(r-1)*Nt+t);
        plot(0:Nfft-1,20*log10(abs(squeeze(demo.Hfreq(r,t,:)))+1e-12), ...
            'LineWidth',1.2);
        grid on; xlabel('Subcarrier'); ylabel('Magnitude (dB)');
        title(sprintf('|H_{%d%d}(k)|',r,t));
    end
end
sgtitle('MIMO channel frequency responses');
saveas(f,fullfile(outDir,'04_channel_frequency_response.png'));
close(f);

%% fig5：stellar compare
f = figure('Color','w','Position',[100 100 1200 400]);
q = demo.X(:);
subplot(1,3,1);
plot(real(q),imag(q),'b.'); axis equal; grid on;
xlabel('In-phase'); ylabel('Quadrature');
title('Transmitted QPSK');

subplot(1,3,2);
q = demo.Xzf(:);
plot(real(q),imag(q),'r.'); axis equal; grid on;
xlabel('In-phase'); ylabel('Quadrature');
title(sprintf('ZF output, %d dB',demoSNR));

subplot(1,3,3);
q = demo.Xmmse(:);
plot(real(q),imag(q),'k.'); axis equal; grid on;
xlabel('In-phase'); ylabel('Quadrature');
title(sprintf('MMSE output, %d dB',demoSNR));
saveas(f,fullfile(outDir,'05_constellation_detection.png'));
close(f);

%% fig5：BER performance
f = figure('Color','w','Position',[100 100 900 650]);
semilogy(EbN0dB,max(berSISO,1e-6),'o-','LineWidth',1.5); hold on;
semilogy(EbN0dB,max(berZF,1e-6),'s-','LineWidth',1.5);
semilogy(EbN0dB,max(berMMSE,1e-6),'d-','LineWidth',1.5);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
legend('SISO-OFDM','2x2 MIMO-ZF','2x2 MIMO-MMSE', ...
    'Location','southwest');
title('Monte Carlo BER comparison');
saveas(f,fullfile(outDir,'06_ber_comparison.png'));
close(f);

%% reserve data
EbN0_dB = EbN0dB(:);
ResultTable = table(EbN0_dB,berSISO(:),berZF(:),berMMSE(:), ...
    'VariableNames',{'EbN0_dB','SISO_OFDM','MIMO_ZF','MIMO_MMSE'});
disp(ResultTable);
save('wireless_mimo_ofdm_visual_results.mat','ResultTable', ...
    'EbN0dB','berSISO','berZF','berMMSE','demo');

fprintf('\n完成。图片已保存到文件夹: %s\n',outDir);

%% ============================================================
function ber = mimo_ofdm_ber(EbN0dB,Nt,Nr,detector, ...
    Nfft,Ncp,Ntap,NdataOFDM,Nframe)

totalErrors = 0;
totalBits = 0;

minErrors = 50;
maxBits = 2e5;

for frame = 1:Nframe
    demo = simulate_frame(EbN0dB,Nt,Nr,Nfft,Ncp,Ntap,NdataOFDM);

    if strcmpi(detector,'ZF')
        detected = demo.Xzf;
    else
        detected = demo.Xmmse;
    end

    % QPSK hard
    bitsHat = zeros(2*numel(detected),1);
    bitsHat(1:2:end) = real(detected(:)) < 0;
    bitsHat(2:2:end) = imag(detected(:)) < 0;

    totalErrors = totalErrors + sum(bitsHat ~= demo.txBits);
    totalBits = totalBits + length(demo.txBits);

    clear demo;

    if totalBits >= maxBits || ...
            (totalErrors >= minErrors && totalBits >= 5e4)
        break;
    end
end

ber = totalErrors/totalBits;
end

%% ============================================================
function out = simulate_frame(EbN0dB,Nt,Nr,Nfft,Ncp,Ntap,NdataOFDM)

N0 = 10^(-EbN0dB/10);
bitsPerQPSK = 2;

%% 生成频率选择性 Rayleigh 信道
hTime = zeros(Nr,Nt,Ntap);

for r = 1:Nr
    for t = 1:Nt
        h = (randn(1,Ntap)+1i*randn(1,Ntap))/sqrt(2);
        h = h/sqrt(sum(abs(h).^2));
        hTime(r,t,:) = h;
    end
end

Hfreq = zeros(Nr,Nt,Nfft);

for r = 1:Nr
    for t = 1:Nt
        h = squeeze(hTime(r,t,:)).';
        Hfreq(r,t,:) = fft([h zeros(1,Nfft-Ntap)]);
    end
end

%% 生成 QPSK 数据
txBits = randi([0 1],bitsPerQPSK*Nfft*Nt*NdataOFDM,1);
bitI = txBits(1:2:end);
bitQ = txBits(2:2:end);

qpsk = ((2*bitI-1)+1i*(2*bitQ-1))/sqrt(2);
Xall = reshape(qpsk,Nfft,Nt,NdataOFDM);

txTime = zeros(Nfft+Ncp,Nt);
rxTime = zeros(Nfft+Ncp,Nr);
Yall = zeros(Nfft,Nr,NdataOFDM);
XzfAll = zeros(Nfft,Nt,NdataOFDM);
XmmseAll = zeros(Nfft,Nt,NdataOFDM);

%% 逐 OFDM 符号传输
for m = 1:NdataOFDM

    X = Xall(:,:,m)/sqrt(Nt);

    for t = 1:Nt
        xTime = ifft(X(:,t));
        txTime(:,t) = [xTime(end-Ncp+1:end);xTime];
    end

    for r = 1:Nr
        y = zeros(Nfft+Ncp,1);

        for t = 1:Nt
            h = squeeze(hTime(r,t,:)).';
            y = y + filter(h,1,txTime(:,t));
        end

        noise = sqrt(N0/2)*(randn(Nfft+Ncp,1)+ ...
            1i*randn(Nfft+Ncp,1));

        rxTime(:,r) = y + noise;
        Yall(:,r,m) = fft(rxTime(Ncp+1:Ncp+Nfft,r));
    end

    %% ZF/MMSE 检测
    for k = 1:Nfft
        Hk = squeeze(Hfreq(:,:,k));
        yk = Yall(k,:,m).';

        Wzf = (Hk'*Hk+1e-8*eye(Nt))\Hk';
        Wmmse = (Hk'*Hk+N0*eye(Nt))\Hk';

        XzfAll(k,:,m) = (Wzf*yk*sqrt(Nt)).';
        XmmseAll(k,:,m) = (Wmmse*yk*sqrt(Nt)).';
    end
end

out.txBits = txBits;
out.hTime = hTime;
out.Hfreq = Hfreq;
out.X = Xall;
out.Xzf = XzfAll;
out.Xmmse = XmmseAll;
out.txTime = txTime;
out.rxTime = rxTime;
end
