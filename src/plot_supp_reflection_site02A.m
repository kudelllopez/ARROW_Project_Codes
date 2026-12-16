%% plot_supp_reflection_site02A.m
% Active-source seismic reflection processing, CMP stacking, and Kirchhoff
% post-stack time migration for Site 02A (Supplement Fig. S10).
%
% External dependency:
%   CREWES MATLAB Toolbox (seg2load, cmpstack, nmor, kirk_mig)
%   https://www.crewes.org/ResearchLinks/FreeSoftware/

clear; close all;

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
addpath(fullfile(script_dir, 'utils'));
cfg = config();

% Verify required CREWES functions are on the MATLAB path
req_fns = {'seg2load', 'cmpstack', 'nmor', 'kirk_mig'};
missing_fns = req_fns(cellfun(@(f) exist(f, 'file') == 0, req_fns));
assert(isempty(missing_fns), ...
    ['Missing CREWES toolbox function(s): %s.\n' ...
     'Download CREWES (https://www.crewes.org/ResearchLinks/FreeSoftware/) ' ...
     'and add it to your MATLAB path via addpath(genpath(crewes_dir)).'], ...
    strjoin(missing_fns, ', '));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%  User Inputs %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
options = [];

% Portable paths from config.m 
dirpath  = [cfg.active_source.site02A.seg2_dir, filesep];
infofile = cfg.active_source.site02A.info_file;
recsfile = cfg.active_source.site02A.recs_file;

assert(exist(infofile, 'file') == 2, 'Source metadata not found: %s', infofile);
assert(exist(recsfile, 'file') == 2, 'Station metadata not found: %s', recsfile);

% This is the file that contains the topography for this particular line
%   1              2            
% StatLat       StatLon
options.topo      = 0; % Turn on if you have a topography correction, off it will just put zero elevation in the topography
options.staticvel = 310; % m/s

% 1) Data Resampling (Use this if your records are quite long or high
% sampling rate... could add an option to also cut length?
options.dataresample = 1; % Switch to turn on or off (1=on, 0=off)
options.Fs_new = 4000; % New Sampling rate desired (Hz)

% Choice if there are records you'd like to mute out, this is hardwired to
% mute the records at zero distance and populate them with zeros.
options.mutetrace = 0; % Switch to turn on or off (1=on, 0=off)
     

% 2) Radon Transform and filter body waves (you will want to test this out
% first with some examples)

% Fix Polarities (should match the size of your record array)
options.fixpol = 1;
options.pols=[1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1];

%%%%%%%%%%%%%%%%%%%%%  End of User Inputs %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Read in the Experiment Metadata and Data
info = readtable(infofile,'HeaderLines',13,'ReadVariableNames',0); % Make sure this matches in your file
recs = readtable(recsfile,'HeaderLines',1,'ReadVariableNames',0);


data=[];

% Initialize the Array
CMPdata=[];
CMPdata.X        = [];
CMPdata.D        = [];
CMPdata.M        = [];
CMPdata.S        = [];
CMPdata.statlats = [];
CMPdata.statlons = [];
CMPdata.statelev = [];
CMPdata.srclats  = [];
CMPdata.srclons  = [];
CMPdata.srcelev  = [];
CMPdata.midplats = [];
CMPdata.midplons = [];
CMPdata.midpelev = [];
CMPdata.traces   = [];
CMPdata.Fs       = [];
CMPdata.T        = [];
CMPdata.src_elev = [];
CMPdata.stat_elev= [];

tic; % Time it
for i=1:size(info,1)

    % Load all the Data into a Structure
    data{i}.seg2file = info.Var9{i}; % SEG2 Filename
    data{i}.line     = info.Var1{i}; % Line #
    data{i}.stack    = info.Var5(i); % # Stacked Shots
    data{i}.srclon   = info.Var6(i); % Source Longitude
    data{i}.srclat   = info.Var7(i); % Source Latitude
    data{i}.srcelev  = info.Var8(i); % Source Elevation
    data{i}.srcloc   = info.Var4(i); % Source Location (m)
    data{i}.x1       = info.Var2(i); % Geophone 1 position (m)
    data{i}.x2       = info.Var3(i); % Geophone n position (m)

    %%%%%%%%
    % seg2load 
    % Proc 1
    % Proc 2
    % Proc 3
   
    % Then assign all the details into the structures below:
    %%%%%%%%
    
     % Read in SEG2 file to trace and header info
    [data{i}.trace,data{i}.header]=seg2load([dirpath,data{i}.seg2file]);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Fix Polarities
    if (options.fixpol == 1)
        data{i}.trace = data{i}.trace.*options.pols;
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Downsample the data to a new resampling rate 
    if (options.dataresample == 1)
        % Get the current record information
        sampint = max(data{i}.header.tr.sampling);
        delay   = max(data{i}.header.tr.delay);
        npts    = size(data{i}.trace,1);
        Fs      = 1/sampint; % Hz
        Fnyq    = 0.5*1/sampint; % Hz
        Tstart = 0-delay; 
        Tend   = Tstart+npts*sampint; 
        T      = linspace(Tstart,Tend,npts);
        
        Tq = min(T):1/options.Fs_new:max(T);
        traceq = interp1(T,data{i}.trace,Tq);
        
        % Replace the amplitude matrix
        data{i}.trace = traceq;
        
        % Sampling interval
        data{i}.sampint=1/options.Fs_new;

        % Start delay
        data{i}.delay=delay;

        % Size of the trace 
        data{i}.npts=size(traceq,1);

        % Sampling Frequency
        data{i}.Fs   = 1/data{i}.sampint; % Hz
        data{i}.Fnyq = 0.5*1/data{i}.sampint; % Hz

        % Time vector
        data{i}.Tstart = 0-data{i}.delay; 
        data{i}.Tend   = data{i}.Tstart+data{i}.npts*data{i}.sampint; 
        data{i}.T      = linspace(data{i}.Tstart,data{i}.Tend,data{i}.npts);   
        clear sampint delay npts Fs Fnyq Tstart Tend T Tq traceq;
        
    else % Just do things normally
        
        % Sampling interval
        data{i}.sampint=max(data{i}.header.tr.sampling);

        % Start delay
        data{i}.delay=max(data{i}.header.tr.delay);

        % Size of the trace 
        data{i}.npts=size(data{i}.trace,1);

        % Sampling Frequency
        data{i}.Fs   = 1/data{i}.sampint; % Hz
        data{i}.Fnyq = 0.5*1/data{i}.sampint; % Hz

        % Time vector
        data{i}.Tstart = 0-data{i}.delay; 
        data{i}.Tend   = data{i}.Tstart+data{i}.npts*data{i}.sampint; 
        data{i}.T      = linspace(data{i}.Tstart,data{i}.Tend,data{i}.npts);
    end
    % End of Trace Resampling
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % To normalize all the traces
    data{i}.maxval=max(max(data{i}.trace(:))); 
    data{i}.minval=min(min(data{i}.trace(:)));
    
    % Station positions
    %X=[header.tr.receiver]; % receiver locations
    data{i}.nrecs  = data{i}.header.rec.traces_rec;
    %data{i}.X      = linspace(data{i}.x1,data{i}.x2,data{i}.nrecs);
    %data{i}.D      = data{i}.X-data{i}.srcloc;                % Distances from source (m)

    % Get the matching geophone information from the recs file:
    vals=strmatch(data{i}.line,recs.Var6,'exact');
    
    data{i}.recs = recs(vals,:);
    
    data{i}.X      = data{i}.recs.Var4; % Assign station positions from station file
    data{i}.D      = data{i}.X-data{i}.srcloc; % Assign distances from station file
    data{i}.M      = data{i}.srcloc+0.5*(data{i}.X-data{i}.srcloc); % Find the location of the midpoint between source and station
    
    % Location of the stations in lat and lon
    data{i}.statlats   = data{i}.recs.Var1;
    data{i}.statlons   = data{i}.recs.Var2;
    data{i}.statelev   = data{i}.recs.Var3;
    
    % Compute the location of the midpoints
    data{i}.midplats   = data{i}.srclat + 0.5*(data{i}.statlats-data{i}.srclat);
    data{i}.midplons   = data{i}.srclon + 0.5*(data{i}.statlons-data{i}.srclon);
    data{i}.midpelev   = data{i}.srcelev + 0.5*(data{i}.statelev-data{i}.srcelev);
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Get the line topography for statics corrections 
    if (options.topo == 1)
        topo = importdata(options.topofile);
        % Get the Elevation at the Source and the Stations
        % topo (x-pos,z-elev)
        data{i}.src_elev  = interp1(topo(:,1),topo(:,2),data{i}.srcloc,'makima');
        data{i}.stat_elev = interp1(topo(:,1),topo(:,2),data{i}.X,'makima');
        
    else % Fill with zeros
        data{i}.src_elev  = 0.0;
        data{i}.stat_elev = zeros(size(data{i}.X));
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % Preliminary Processing Steps
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % For muting the source trace
    if (options.mutetrace == 1)
        % Mute the Source Trace (Important)
        data{i}.trace(:,(data{i}.D == 0))=1e-18;
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Radon Transform Filtering
    options.radontrans=0;
    options.rayps=[-1/300,1/300]; % Ray Parameter Space for Radon Transform (s/km)
    options.mu = 5e-2; % Damping factor for Radon Transform

    if (options.radontrans == 1)
        
        % Sample interpolation
        P_axis=linspace(options.rayps(1),options.rayps(2),501); % Get the rayparameter space you want to explore
        delta=min(abs(data{i}.D)); % Find the reference distance (m)

        % Mute the Source Trace (Important)
        filt=data{i}.trace;
       
        % Transform into the Radon Domain
        R=Radon_inverse(data{i}.T,data{i}.D',filt',P_axis,ones(size(data{i}.D')),delta,'Linear','L2',options.mu);

        % Now Filter in the Radon Domain
        % Choose your ray parameter/delay time space (tau) for filtering in the
        % Radon Domain, YMMV
        options.tauf = [0.000 0.0225]; % Delay time window in seconds to cut out (this gets things going through the origin)
        options.raypsf1 = [-1/1500 1/1500]; % Rayparameters to filter out (cuts out up to the S-wave slowness)
        options.raypsf2 = [-1/800 1/800]; % Rayparameters to filter out (cuts out up to the S-wave slowness)
        
        % Filter 1:
        Rf=zeros(size(R))+1; % Make a filter that keeps everything
        valsp=find(P_axis >= options.raypsf1(1) | P_axis <= options.raypsf1(2)); % Find the rayp to omit (Note the | is "or")
        valst=find(data{i}.T >= options.tauf(1) & data{i}.T <= options.tauf(2)); % Time window to omit
        Rf(valsp,valst)=0; % Remove these values by nulling them in the Radon filter

        % Filter 2:
        valsp=find(P_axis >= options.raypsf2(2)); % Some additional clean up
        Rf(valsp,:)=0;
        valsp=find(P_axis <= options.raypsf2(1)); % Some additional clean up
        Rf(valsp,:)=0;

        % Convolve your filter with the Radon Space
        Rf=R.*Rf;

        A=Radon_forward(data{i}.T,P_axis,Rf,(data{i}.D)',delta,'linear'); % Back to the time and distance domain
        
%        data{i}.radon=A';
        data{i}.trace=A';
        clear R P_axis delta R tau1 Rf valsp valst A filt
       
        
    end
    % End of Radon Processing
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


    % Consolidate the Data into One Huge Datatable
    CMPdata.X        = [CMPdata.X; data{i}.X];
    CMPdata.D        = [CMPdata.D; data{i}.D];
    CMPdata.M        = [CMPdata.M; data{i}.M];
    CMPdata.S        = [CMPdata.S; zeros(size(data{i}.X))+data{i}.srcloc];
    CMPdata.statlats = [CMPdata.statlats; data{i}.statlats];
    CMPdata.statlons = [CMPdata.statlons; data{i}.statlons];
    CMPdata.statelev = [CMPdata.statelev; data{i}.statelev];
    CMPdata.srclats  = [CMPdata.srclats; zeros(size(data{i}.statlats))+data{i}.srclat];
    CMPdata.srclons  = [CMPdata.srclons; zeros(size(data{i}.statlons))+data{i}.srclon];
    CMPdata.srcelev  = [CMPdata.srcelev; zeros(size(data{i}.statelev))+data{i}.srcelev];
    CMPdata.midplats = [CMPdata.midplats; data{i}.midplats];
    CMPdata.midplons = [CMPdata.midplons; data{i}.midplons];
    CMPdata.midpelev = [CMPdata.midpelev; data{i}.midpelev];
    CMPdata.src_elev = [CMPdata.src_elev; data{i}.src_elev];
    CMPdata.stat_elev= [CMPdata.stat_elev; data{i}.stat_elev];

    % Grab some data information
    CMPdata.traces   = [CMPdata.traces; data{i}.trace'];
    CMPdata.Fs       = [CMPdata.Fs; zeros(size(data{i}.X))+data{i}.Fs];
    CMPdata.T        = [CMPdata.T;  zeros(size(data{i}.trace'))+data{i}.T];
    
    
    
end
toc

%--------------------------------------------------------------------------
%% Compute statics correction and Apply to the data

CMPdata.tshift = [];
CMPdata.shifted = [];

% Find the datum to correct to, this should be tied to the lowest elevation
% observed in the dataset (Hence why I am doing it here so that the datum
% doesn't change if the shot is lower (or higher) than the stations.
datum = min([CMPdata.src_elev; CMPdata.stat_elev]);
        
for i = 1:length(data)        
    data{i}.tshift    = 1*(data{i}.src_elev+data{i}.stat_elev - 2*datum)./options.staticvel;
    CMPdata.tshift = [CMPdata.tshift; data{i}.tshift]; % Keep a vector with the time shifts
    pts = ceil(data{i}.tshift./data{i}.sampint);
    
    
    for j=1:length(pts)
        
       shifted = data{i}.trace(:,j)*0;
       ept = length(data{i}.trace(1+(pts-min(pts)):end,j));
       shifted(1:ept) = data{i}.trace(1+(pts-min(pts)):end,j);
       data{i}.shifted(:,j)=shifted;
        
        
    end
    
    CMPdata.shifted = [CMPdata.shifted; data{i}.shifted'];
end

%--------------------------------------------------------------------------


%--------------------------------------------------------------------------
%% Plot a Total Station Gather by Distance Time

filt=CMPdata.traces'; % Get all the data
T=data{1}.T;

[B,I]=sort(abs(CMPdata.D));

lowpass  = 20; % (Hz)
highpass = 500; % (Hz)
Nord = 2; taper= 0.01;
[tmpZ,tmpP,tmpK] = butter(Nord,[lowpass/data{1}.Fnyq highpass/data{1}.Fnyq],'bandpass'); % Bandpass Filter
[SOS,G] = zp2sos(tmpZ,tmpP,tmpK);    
filt = filtfilt(SOS,G,filt); % Applies the filter to the data


%--------------------------------------------------------------------------

%--------------------------------------------------------------------------
%% Assemble Common Midpoint Gathers

[C,ia,ic]=unique(CMPdata.M); % This just finds the midpoints that have unique locations, it might be desirable to bin the data together?

%ia => original categories
%ic => category C assigned to each value

CMPs=[]; f=[];

for i=1:length(C)

    vals = (ic == i); % Find the midpoints that match this CMP
    
    fold = length(find(vals > 0)); % Find the number of records in this CMP
    
    CMPs{i}.fold     = fold;
    CMPs{i}.X        = CMPdata.X(vals);
    CMPs{i}.D        = CMPdata.D(vals);
    CMPs{i}.M        = CMPdata.M(vals);
    CMPs{i}.S        = CMPdata.S(vals);
    CMPs{i}.statlats = CMPdata.statlats(vals);
    CMPs{i}.statlons = CMPdata.statlons(vals);
    CMPs{i}.statelev = CMPdata.statelev(vals);
    CMPs{i}.srclats  = CMPdata.srclats(vals);
    CMPs{i}.srclons  = CMPdata.srclons(vals);
    CMPs{i}.srcelev  = CMPdata.srcelev(vals);
    CMPs{i}.midplats = CMPdata.midplats(vals);
    CMPs{i}.midplons = CMPdata.midplons(vals);
    CMPs{i}.midpelev = CMPdata.midpelev(vals);
    CMPs{i}.traces   = CMPdata.traces(vals,:);
    CMPs{i}.shifted  = CMPdata.shifted(vals,:);
    CMPs{i}.Fs       = CMPdata.Fs(vals);
    CMPs{i}.T        = CMPdata.T(vals,:);
    CMPs{i}.O        = (CMPdata.X(vals)-CMPdata.S(vals)); % Reciever-Source Offset
    f = [f;fold]; % Keep track of the fold in the CMP stacks
    
end
    

%--------------------------------------------------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% CMP Stack using Crewes

%filtf1 = [70, 80]; % frequency filter bandpass
filtf1 = [10, 5]; % frequency filter bandpass
filtf2 = [1000, 5];
filtk1 = [-0.025 -0.035]; % fk filter bandpass
filtk2 = [0.025 0.035];
fk_va1 = 330; %300; % minumum apparent velocity defining the rejection fan. 
fk_va2 = 760; %650; % maximum apparent velocity defining the rejection fan va2>va1.
dv     = 100; % with of the taper on the edge of the rejection fan in velocityunits
tint   = 0.005;

jj = 75;%35; % Which CMP to do a velocity analysis on 

% Mute each velocity in cvel
cvel=fk_va1:5:fk_va2; 
tw=[0.0045 0.0035]; 
tp=0.25;

cr = []; % Make a structure for the Crewes analysis

% For single component data
comps=(1:1:size(CMPdata.traces,1)); % Select the component
comp =1:1:size(data{1}.trace,2);

% Get the Time Vectors
cr.t        = CMPdata.T(1,:);     % Time Vector(s)

% Create the data matrix and apply any pre-stack processes
for i = 1:length(data)
    
    cr.xrec{1,i}   = data{i}.X(comp);
    cr.xshots(i)   = data{i}.srcloc;
    cr.dist{1,i}   = data{i}.D(comp); 
    cr.stacks{1,i} = data{i}.stack;
   
    % Get the Amplitudes
    filt = data{i}.trace(:,comp);
    
    % Normalize the Amplitudes by stack fold
    filt = filt./cr.stacks{1,i};

    % Normalize the Amplitudes by peak amplitude
    filt = filt./max(abs(filt),2);
    
    % Apply a Bandpass Filter
    %filt = filtf(filt,cr.t, filtf1, filtf2);
    
    % Apply a Bandpass filter
    filt=tukeywin(length(filt),0.01).*(filt);
    % Apply the filtering to the time series
    Nord = 2; 
    [tmpZ,tmpP,tmpK] = butter(Nord,[filtf1(1)/data{i}.Fnyq filtf2(1)/data{i}.Fnyq],'bandpass'); % Bandpass Filter
    %[tmpZ,tmpP,tmpK] = butter(Nord,highpass/Fnyq,'low'); % Lowpass Filter
    %[tmpZ,tmpP,tmpK] = butter(Nord,lowhigh/Fnyq,'high'); % Highpass Filter
    [SOS,G] = zp2sos(tmpZ,tmpP,tmpK);    
    filt = filtfilt(SOS,G,filt); % Applies the filter to the data    

    % Mute each velocity in cvel
    for j = 1:length(cvel)
        for ii = 1:length(cr.dist{1,i})
            % Find the time window where the taper window exists
            Tm=((data{i}.Tstart-tw(1)):data{i}.sampint:(data{i}.Tend+tw(2))); % Pad out the time vector for cases where the taper exceeds the size of the orignal Time vector
            vals = find(Tm<=(abs(cr.dist{1,i}(ii))./cvel(j)+tw(2)) & Tm>=(abs(cr.dist{1,i}(ii))./cvel(j)-tw(1)));

            % Construct the taper
            Am=Tm*0+1; % Create a mute vector    
            Am(vals)=(1-tukeywin(length(Am(vals)),tp)); % Taper the muted phase

            % Pick out the time window that exists in the data
            mute=Am(Tm >= data{i}.Tstart & Tm < data{i}.Tend);
            filt(:,ii)=filt(:,ii).*mute(1:length(cr.t))';
        end
    end
    
    
    % Normalize
    % FIX this to a time window?
    filt=filt./max(filt(4001:8001,:));
    
    
    % Remove stations close to source
    filt(:,(abs(cr.dist{1,i}) < 0.5))=1e-18;
      

    % Clean out any NaN created
    filt(isnan(filt))=0;
    
    %filt = data{i}.trace(:,comp);
    % Assign to the data matrix
    cr.shots{1,i}  = filt;

end


% Velocity Analysis
[B,I]=sort(cr.dist{1,i}); % Sort into distance alignment

%% Set up Reflection Array

cr.spacing = (data{1}.x2 - data{1}.x1)/(data{1}.nrecs-1);
cr.cmpstart = min(CMPdata.M)-5;
cr.cmpend   = max(CMPdata.M)+5;

% Set the CMP Parameters
cr.cmp      = [cr.spacing cr.cmpstart cr.cmpend];           % CMP interval (m), Start (m) and End (m) of the CMP - make sure this spans the full space (if a CMP falls outside of your region it will produce an error)
cr.xv       = linspace(cr.cmpstart,cr.cmpend,floor(cr.cmpend-cr.cmpstart)+1); % Use a space that is 0,1000 every meter
cr.velocity = 3500;                     % RMS Velocity (m/s)
cr.velrms   = ones(length(cr.t),length(cr.xv)).*cr.velocity; % Velocity grid


%% CMP and NMOR Corrections
[cr.stack,cr.xcmp,cr.stackfold,cr.gathers,cr.xoffs]=cmpstack(cr.shots,cr.t,cr.xrec,cr.xshots,cr.cmp,cr.velrms,cr.t,cr.xv);

%% Migration

tcor = 0.000; % Time correction (based on peak pick on P)
migv=300;

miglength=2; % Scale of features to be migrated (here in m)
maxdipang=50; % Maximum dip angle to migrate to

vals=(cr.t>=0); % Only migrate times that occur later than zero.
% Kirchoff migration
[seismig,tmig,xmig]=kirk_mig(cr.stack(vals,:),migv,cr.t(vals),cr.xcmp,[miglength 0.05*miglength 1 maxdipang 0.15*maxdipang 1]);

%% Processing Steps
tic

% Filtering
filter   = 1; % 0=off/1=on Filter the data
lowpass  = 250; % (Hz)
highpass = 600; % (Hz)

% Automatic Gain Control
autogainc = 0; % 0=off/1=on
tint      = 0.0025; % Window size (s) for AGC

% Normalize each record to 1
normalize = 0; % 0=off/1=on

% Phase Muting
phasemute = 1; % 0=off/1=on For muting specific arrivals in the data
cvel      = fk_va1:10:fk_va2;     % Velocities of waves to mute (m/s)
tw        = [.001 0.05];%[0.05 0.15]; % Taper width in seconds [start stop]
tp        = 0.25;          % Taper percent

% Trace Muting
tracemute = 1; % 0=off/1=on For muting specific arrivals in the data
dists=[0 5 ]; % Station-Receiver Distances to Mute
stats=[]; % Specific Station Distance to Mute


% Plotting Option Limits
climit=[-0.015 0.015];  % amplitude scaling
ylimit=[0 1]; % Time limit (for zooming)


% Plotting Figures
figplot = 0; % 0=off/1=on for plotting summary figures

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Processing multiple shots
stack=[];
midpts=[];

for cmp = 1:size(CMPs,2) %50:50 % Which data gather to visualize

    shot=1; % Reference information
    %--------------------------------------------------------------------------
    % Raw Data
%    A    = data{shot}.trace;   % Amplitudes
%    X    = data{shot}.X;       % Station positions (m)
%    T    = data{shot}.T;       % Time (s)
%    S    = data{shot}.srcloc;  % Source location (m)
%    D    = data{shot}.D;       % Distances from source (m)

    % For processing a CMP gather:
    %cmp=50;
%    A    = CMPs{cmp}.traces';   % Amplitudes
    A    = CMPs{cmp}.shifted';   % Amplitudes
    X    = CMPs{cmp}.X;       % Station positions (m)
    T    = CMPs{cmp}.T(1,:);       % Time (s)
    S    = CMPs{cmp}.S;  % Source location (m)
    D    = CMPs{cmp}.D;       % Distances from source (m)
    M    = CMPs{cmp}.M;       % Midpoint Location (m)
    O    = CMPs{cmp}.O;       % Distance of station from Midpoint (m)
   
    
    midpts(cmp)=unique(CMPs{cmp}.M);
    
    % For RAW Data
    if (figplot == 1)
        figure('Position',[0 0 720 720]);
        colormap(crameri('davos'));
        pcolor(O,T,A./max(A));
        shading flat;

        % Label the Plot
        title(['RAW ',data{shot}.seg2file,' | ',data{shot}.line,' | ','shotloc (m): ',num2str(data{shot}.srcloc)])
        xlabel('Offset (m)'); ylabel('Time (s)');
        set(gca, 'YDir', 'reverse' ); set(gca,'FontSize',20);
        caxis(climit); ylim(ylimit);
        c=colorbar; c.Label.String = 'Amplitude [DU]';
        c.Location = 'eastoutside';
    end
    
    % Get the raw data
    filt=A;
    %--------------------------------------------------------------------------


    %--------------------------------------------------------------------------    
    % Filter the Data
    if (filter == 1)

        %Detrend and Taper the Data
        filt=tukeywin(length(filt),0.01).*(filt);

        % Displacement to Acceleration
        %filt=gradient(gradient(filt,tvec),tvec); 

        % Apply the filtering to the time series
        Nord = 2; 
        [tmpZ,tmpP,tmpK] = butter(Nord,[lowpass/data{shot}.Fnyq highpass/data{shot}.Fnyq],'bandpass'); % Bandpass Filter
        %[tmpZ,tmpP,tmpK] = butter(Nord,highpass/Fnyq,'low'); % Lowpass Filter
        %[tmpZ,tmpP,tmpK] = butter(Nord,lowhigh/Fnyq,'high'); % Highpass Filter
        [SOS,G] = zp2sos(tmpZ,tmpP,tmpK);    
        filt = filtfilt(SOS,G,filt); % Applies the filter to the data

        if (figplot == 1)
            figure('Position',[0 0 720 720]);
            colormap(crameri('davos'));

            pcolor(O,T,filt./max(filt)); hold on;
            %pcolor(D,T,filt./max(filt)); hold on;
            %pcolor(D,T,filt); hold on;
            shading flat;


            title(['FILTERED ',data{shot}.seg2file,' | ',data{shot}.line,' | ','shotloc (m): ',num2str(data{shot}.srcloc),' low=',num2str(lowpass),' high=',num2str(highpass)])
            xlabel('Offset (m)'); ylabel('Time (s)');
            set(gca, 'YDir', 'reverse' ); set(gca,'FontSize',20);
            caxis(climit); ylim(ylimit);
            c=colorbar; c.Label.String = 'Amplitude [DU]';
            c.Location = 'eastoutside';
        end
        
    end
    %--------------------------------------------------------------------------

    %--------------------------------------------------------------------------
    % Normalize to 1
    if (normalize == 1)

        filt=filt./max(filt);
        
        % Correct the amplitudes
        

        % Plot the Result
        if (figplot == 1)
            figure('Position',[0 0 720 720]);
            colormap(crameri('davos'));

            % Plot the Seismograms
            pcolor(O,T,filt); hold on;
            %pcolor(D,T,filt./max(filt)); hold on;
            %pcolor(D,T,filt); hold on;
            shading flat;

            % Plot the location of the velocities used
            for i=1:length(cvel)
                plot(D,abs(D)/cvel(i),'.r');
            end

            % Label the Plots
            title(['Normalized ',data{shot}.seg2file,' | ',data{shot}.line,' | ','shotloc (m): ',num2str(data{shot}.srcloc)])
            xlabel('Offset (m)'); ylabel('Time (s)');
            set(gca, 'YDir', 'reverse' ); set(gca,'FontSize',20);
            caxis(climit); ylim(ylimit);
            c=colorbar; c.Label.String = 'Amplitude [DU]'; c.Location = 'eastoutside';
        end
        
    end
    %--------------------------------------------------------------------------

    %--------------------------------------------------------------------------
    % AGC (Automatic Gain Control)
    if (autogainc == 1)

        % Compute the moving average
        for i = 1:size(filt,2)
        
            %tint=0.1;
%            tvec=data{shot}.Tstart:tint:data{shot}.Tend;
            tvec=min(T):tint:max(T);

            
            rmsv=[];
            for j=1:length(tvec)             
                rmsv(j)=rms(filt(T>=tvec(j)&T<tvec(j)+tint,i));
            end
            rmsvi = interp1(tvec,rmsv,T);
            
            filt(:,i)=filt(:,i)./rmsvi';
        
        end
        % Interpolate the values
        
        % Correct the amplitudes
        

        % Plot the Result
        if (figplot == 1)
            figure('Position',[0 0 720 720]);
            colormap(crameri('davos'));

            % Plot the Seismograms
            pcolor(O,T,filt./max(filt)); hold on;
            %pcolor(D,T,filt./max(filt)); hold on;
            %pcolor(D,T,filt); hold on;
            shading flat;

            % Plot the location of the velocities used
            for i=1:length(cvel)
                plot(D,abs(D)/cvel(i),'.r');
            end

            % Label the Plots
            title(['AGC ',data{shot}.seg2file,' | ',data{shot}.line,' | ','shotloc (m): ',num2str(data{shot}.srcloc),' AGC=',num2str(tint)])
            xlabel('Offset (m)'); ylabel('Time (s)');
            set(gca, 'YDir', 'reverse' ); set(gca,'FontSize',20);
            caxis(climit); ylim(ylimit);
            c=colorbar; c.Label.String = 'Amplitude [DU]'; c.Location = 'eastoutside';
        end
        
    end
    %--------------------------------------------------------------------------

    %--------------------------------------------------------------------------
    % Phase muting
    if (phasemute == 1)

        % Mute each velocity in cvel
        for j = 1:length(cvel)
            for i = 1:length(X)
                % Find the time window where the taper window exists
                Tm=((data{shot}.Tstart-tw(1)):data{shot}.sampint:(data{shot}.Tend+tw(2))); % Pad out the time vector for cases where the taper exceeds the size of the orignal Time vector
                vals = find(Tm<=(abs(D(i))./cvel(j)+tw(2)) & Tm>=(abs(D(i))./cvel(j)-tw(1)));

                % Construct the taper
                Am=Tm*0+1; % Create a mute vector    
                Am(vals)=(1-tukeywin(length(Am(vals)),tp)); % Taper the muted phase

                % Pick out the time window that exists in the data
                mute=Am(Tm >= data{shot}.Tstart & Tm < data{shot}.Tend);
                filt(:,i)=filt(:,i).*mute(1:length(T))';
            end
        end

        % Plot the Result
        if (figplot == 1)
            figure('Position',[0 0 720 720]);
            colormap(crameri('davos'));

            % Plot the Seismograms
            pcolor(O,T,filt./max(filt)); hold on; shading flat;

            % Plot the location of the velocities used
            for i=1:length(cvel)
                plot(D,abs(D)/cvel(i),'.r');
            end

            % Label the Plots
            title(['PHASE MUTED ',data{shot}.seg2file,' | ',data{shot}.line,' | ','shotloc (m): ',num2str(data{shot}.srcloc)])
            xlabel('Offset (m)'); ylabel('Time (s)');
            set(gca, 'YDir', 'reverse' ); set(gca,'FontSize',20);
            caxis(climit); ylim(ylimit);
            c=colorbar; c.Label.String = 'Amplitude [DU]';
            c.Location = 'eastoutside';
        end
        
    end
    %--------------------------------------------------------------------------
    
    %--------------------------------------------------------------------------
    % Trace muting
    if (tracemute == 1)
       
        
        % Mute user chosen distances
        for j = 1:length(dists)
            filt(:,(D == dists(j)))=1e-18;        
        end
        for j= 1:length(stats)
            filt(:,(X == stats(j)))=1e-18;        
        end
        

        % Plot the Result
        if (figplot == 1)
            figure('Position',[0 0 720 720]);
            colormap(crameri('davos'));

            % Plot the Seismograms
            pcolor(O,T,filt./max(filt)); hold on;
            %pcolor(D,T,filt./max(filt)); hold on;
            %pcolor(D,T,filt); hold on;
            shading flat;

            % Plot the location of the velocities used
            %for i=1:length(cvel)
            %    plot(D,abs(D)/cvel(i),'.r');
            %end

            % Label the Plots
            title(['TRACE MUTED ',data{shot}.seg2file,' | ',data{shot}.line,' | ','shotloc (m): ',num2str(data{shot}.srcloc)])
            xlabel('Offset (m)'); ylabel('Time (s)');
            set(gca, 'YDir', 'reverse' ); set(gca,'FontSize',20);
            caxis(climit); ylim(ylimit);
            c=colorbar; c.Label.String = 'Amplitude [DU]';
            c.Location = 'eastoutside';
        end
        
        
    end
    %--------------------------------------------------------------------------
    % Normal Moveout Correction

        v=T*0; % NMO velocity to use

        % Layered Case (e.g., from a Velocity Analysis)

        v(T<=0.20)=2250;
        v(T>0.20)=3800;        
        
               
        % Amps/Time/Src-Rec offset/Velocity/RemoveNMORflag/ %to_use / %taper /cosine
        P=(X-S);
        
        sout=nmor(filt,T,P,v',1,[30 10.0 1]);
        CMPs{cmp}.stack=sum(sout,2)./CMPs{cmp}.fold;
        stack(:,cmp)=sum(sout,2)./CMPs{cmp}.fold;

        CMPs{cmp}.filt=filt;
        
        % Plot the Result
        if (figplot == 1)
            %ylimit=[0.0 0.35];
            figure;
            colormap(gray)
            
            subplot(3,2,1)
            pcolor(P,T,A./max(A)); shading flat; set(gca, 'YDir', 'reverse' );
            caxis([-1 1]); ylim(ylimit);
            xlabel('Offset (m)'); ylabel('Time (s)');title('Raw data CMP');

            subplot(3,2,2)
            plot(sum(A,2),T)
            set(gca, 'YDir', 'reverse' )
            ylim(ylimit);xlabel('Amplitude'); ylabel('Time (s)');title('Stack');

            subplot(3,2,3)
            pcolor(P,T,filt./max(filt)); shading flat; set(gca, 'YDir', 'reverse' );
            caxis([-1 1]);ylim(ylimit)
            xlabel('Offset (m)'); ylabel('Time (s)');title('Processed data');

            subplot(3,2,4)
            plot(sum(filt,2),T);set(gca, 'YDir', 'reverse' );ylim(ylimit)
            xlabel('Amplitude'); ylabel('Time (s)');
            
            subplot(3,2,5)
            pcolor(P,T,sout./max(sout)); shading flat; set(gca, 'YDir', 'reverse' );
            caxis([-1 1]);ylim(ylimit);xlabel('Offset (m)'); ylabel('Time (s)');
            title('NMO Corrected data');

            subplot(3,2,6)
            plot(sum(sout,2),T)
            set(gca, 'YDir', 'reverse' );ylim(ylimit);xlabel('Amplitude'); ylabel('Time (s)');
        end
    %--------------------------------------------------------------------------
    
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

toc

stack_f=stack;

tcor = 0.000; % Time correction (based on peak pick on P)
migv=3000;

miglength=2; % Scale of features to be migrated (here in m)
maxdipang=20; % Maximum dip angle to migrate to

vals=(T>=0); % Only migrate times that occur later than zero.

[seismig,tmig,xmig]=kirk_mig(stack_f(vals,:),migv,T(vals),midpts,[miglength 0.05*miglength 1 maxdipang 0.15*maxdipang 1]);


fig_s10 = figure('Color', 'w', 'Position', [100, 100, 1200, 600]);
if exist('crameri', 'file') == 2
    cpt = crameri('roma');
else
    cpt = parula(256);
end

subplot(1, 8, 1:3);
imagesc(midpts, T - tcor, stack_f); hold on;
colormap(cpt);
xlabel('Midpoint (m)'); ylabel('Time (s)');
title('Raw Zero Offset Stacks');
ylim(ylimit); clim([-1 1]);
set(gca, 'FontSize', 15);

subplot(1, 8, 4:6);
imagesc(xmig, tmig - tcor, seismig); hold on;
colormap(cpt);
xlabel('Midpoint (m)');
title('Kirchhoff Migration');
ylim(ylimit); clim([-0.002 0.002]);
set(gca, 'FontSize', 15); yticklabels({});

subplot(1, 8, 7:8);
plot(sum(seismig, 2), tmig - tcor);
set(gca, 'YDir', 'reverse');
xlabel('Stacked Amplitude');
ylim(ylimit);
set(gca, 'FontSize', 15); yticklabels({});

% Save derived stack to results/derived/ and figure to results/figures/
mean_reflect_02A = sum(stack_f, 2);
time = tmig - tcor;
out_mat = fullfile(cfg.paths.derived, 'mean_stack_reflect_02A.mat');
save(out_mat, 'mean_reflect_02A', 'time');

save_figure(fig_s10, cfg.paths.figures, 'Supp_FigS10_reflection_site02A');

fprintf('\n=== plot_supp_reflection_site02A Summary ===\n');
fprintf('CMP gathers processed : %d\n', size(CMPs, 2));
fprintf('Saved reflection stack -> %s\n', out_mat);
fprintf('Saved Fig. S10         -> %s.{png,svg}\n', ...
    fullfile(cfg.paths.figures, 'Supp_FigS10_reflection_site02A'));
