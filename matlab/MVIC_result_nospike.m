%Final MVIC values to apply baseline for squat emg trials.
%stored at MVIC_result Folder


clear
clc

CodeFolder = pwd;
addpath(CodeFolder)

cd ..
MainFolder = pwd;
MVICfolder = strcat(MainFolder,'\MVIC_nospike');
for groupi = 1:2%:2
    groupname = {'ACL','Healthy'};
    if groupi ==1
        n = 10;
        start = 1;
        emgn = 16;
        subplotn = 4;
        
    else
        n=13;
        start = 1;
        emgn = 8;
        subplotn = 2;
        
    end
    for subjecti = 1:n%1:n  %%number of subjects
        
        
        subjectMVICfile = char(strcat(MVICfolder, '\',groupname(groupi),'\S',num2str(subjecti),...
            '\MVIC.xlsx'));%C:\Users\Namwoong\Desktop\Squat_anal\MVIC\ACL\S1\MVIC.xlsx
        Data = [];
        Data = importdata(subjectMVICfile);
        %% Remove any DC offset. Important!
        Data = Data(:,:);
        Data = detrend(Data);
        
        L = length(Data);
        figure(1)
        for datai = 1:emgn
            subplot(4,4,datai)
            plot(Data(:,datai))
            grid
        end
        
        %% FFT to find cutoff frequencies for BP filter
        fs = 2000; %sampling frequency
        %frequency resolution = fs/L;
        %frequency range for FFT
        %FFT frequency range is defined as frequency resolution from -
        %to 1/2 data length
        f = fs*(0:(L/2))/L;
        figure(2)
        for emgi = 1:emgn
            p1 = fft(Data(:,emgi));
            p1 = abs(p1/L);
            p1 = p1(1:L/2+1);
            p1(2:end-1) = 2*p1(2:end-1);
            subplot(4,4,emgi)
            plot(f,p1)
            grid
        end
        
        %% BP filter
        fnyq = fs/2;
        fcuthigh = 10;
        fcutlow = 450;
        %4th order butterworth BP filter
        [b,a] = butter(4,[fcuthigh, fcutlow]/fnyq,'bandpass');
        
        for emgi = 1:emgn
%             if emgi ==9
%                 Data(:,emgn) = filtfilt(b,a,Data(:,emgn));
%                 Data(:,emgn) = medfilt1(Data(:,emgn),4);
%             end
            Data(:,emgn) = filtfilt(b,a,Data(:,emgn));
        end
        %% Full wave rectification
        rec_signal = zeros(length(Data),emgn);
        for emgi = 1:emgn
            rec_signal(:,emgi) = abs(Data(:,emgi));
        end
        %% Plotting signal after BP filter and rectification
        figure(3)
        for emgi = 1:emgn
            subplot(4,4,emgi);
            plot(rec_signal(:,emgi));
            grid
        end
        %         pause;
        %% RMS envelope (moving average) = mean power of signal
        window = 50;
        envolope = zeros(L,emgn);
        figure(4)
        MVIC = [];
        for emgi = 1:emgn
            envelope(:,emgi) = sqrt(movmean((rec_signal(:,emgi).^2),window));
            subplot(4,4,emgi)
            plot(envelope(:,emgi))
            MVIC(emgi) = mean(envelope(:,emgi));
        end
        disp(subjecti)
        %         pause;
        MVIC_resultFolder = char(strcat(MainFolder,'\MVIC_result_nospike\',groupname(groupi),'\S',num2str(subjecti)));
        mkdir(MVIC_resultFolder)
        filename = strcat(MVIC_resultFolder, '\MVIC.xlsx');
        xlswrite(filename, MVIC)
    end
    
    
    
end



cd(CodeFolder)