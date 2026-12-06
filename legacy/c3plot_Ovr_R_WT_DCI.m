clear;clc

pNames = {'MERRA2', 'ERA5','JRA55','NCEP', 'AIRS'};

nr = 180; nc = 360;

%% Calculating DCI

h_all = NaN(nr,nc,size(pNames,2));
R_all = NaN(nr,nc,size(pNames,2));

for i = 1:size(pNames,2)
    try
        load(['R_WT_',pNames{1, i},'.mat'])
        h = zeros(nr,nc);
        h(pall<0.05) = 1;
        h_all(:,:,i) = h;
        R_all(:,:,i) = Rall;
    catch
    end
    
end

DCI = (1/size(pNames,2)).*sum((h_all.*R_all)./abs(R_all),3,'omitnan');
NS = sum(h_all,3,'omitnan');
maxDCI = NS./size(pNames,2); % NS/ND
deltaDCI = maxDCI - abs(DCI);

nanmap = sum(isnan(R_all),3);

maxDCI(nanmap >0) = NaN; %Fig1a
DCI(nanmap >0) = NaN; %Fig1b
deltaDCI(nanmap >0) = NaN; %Fig1c

Rmean = mean(R_all,3,'omitnan');

data = R_all(:);
sum(data>0.3)/sum(~isnan(data))

%% plotting parameters

lat = 89.5:-1:-89.5; lon = -179.5:1:179.5;
[LON,LAT] = meshgrid(lon,lat);

sc1=cbrewer('seq', 'Reds', 30); % color scheme
sc2=cbrewer('div', 'RdBu', 30); % color scheme for presenting differences

fz = 10; % font size

coast=load('coast');
load worldlo

latlim=[-90 90]; lonlim=[-180 180]; % you can change this latlim and lonlim to define the window you want to show

%% plotting R

close all

for k =1:size(pNames,2)
figure(k)

map_data = R_all(:,:,k);

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,'MapLonLimit',lonlim,...
    'MLineLocation',60,'PLineLocation',30, 'PLabelLocation', 30, 'MLabelParallel', ...
    'south', 'grid', 'off', 'GColor',0.8*[1,1,1], 'GLineStyle','-', ...
    'LabelFormat','signed')

hold on
pcolorm(LAT,LON,map_data);
framem('FEdgeColor','black','FLineWidth',0.5)
mlabel('MLabelLocation',60,'FontSize',10)
plabel('PLabelLocation',30,'FontSize',10)

h = displaym(POline(2)); % coastline only
set(h,'color',0.25*[1,0,0],'LineWidth',0.5)

h = displaym(DNline(2));
set(h,'color',0.25*[1,0,0],'LineWidth',0.5)

axis off
axis tight

hold off

colormap(sc2)
c = colorbar('location','eastoutside');
caxis([-1,1])
set(c,'TickLabelInterpreter','latex', 'Ticks',-1:0.5:1);

set(gcf,'Color','white');
set(gcf,'Renderer','painters');
set(gca,'fontsize',fz);

pdfprint(['R_WD_',pNames{1, k},'.png'],'Width',22.5,'Height',12.5,'Position',[2.5,2,16.0,10.5]);

end

%% plotting Rmean

close all

figure(k+1)

map_data = Rmean;

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,'MapLonLimit',lonlim,...
    'MLineLocation',60,'PLineLocation',30, 'PLabelLocation', 30, 'MLabelParallel', ...
    'south', 'grid', 'off', 'GColor',0.8*[1,1,1], 'GLineStyle','-', ...
    'LabelFormat','signed')

hold on
pcolorm(LAT,LON,map_data);
framem('FEdgeColor','black','FLineWidth',0.5)
mlabel('MLabelLocation',60,'FontSize',10)
plabel('PLabelLocation',30,'FontSize',10)

h = displaym(POline(2)); % coastline only
set(h,'color',0.25*[1,0,0],'LineWidth',0.5)

h = displaym(DNline(2));
set(h,'color',0.25*[1,0,0],'LineWidth',0.5)

axis off
axis tight

hold off

colormap(sc2)
c = colorbar('location','eastoutside');
caxis([-1,1])
set(c,'TickLabelInterpreter','latex', 'Ticks',-1:0.5:1);

set(gcf,'Color','white');
set(gcf,'Renderer','painters');
set(gca,'fontsize',fz);

pdfprint('Mean_R_WD.png','Width',22.5,'Height',12.5,'Position',[2.5,2,16.0,10.5]);

%% plotting DCI

close all

figure(k+2)

map_data = DCI;

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,'MapLonLimit',lonlim,...
    'MLineLocation',60,'PLineLocation',30, 'PLabelLocation', 30, 'MLabelParallel', ...
    'south', 'grid', 'off', 'GColor',0.8*[1,1,1], 'GLineStyle','-', ...
    'LabelFormat','signed')

hold on
pcolorm(LAT,LON,map_data);
framem('FEdgeColor','black','FLineWidth',0.5)
mlabel('MLabelLocation',60,'FontSize',10)
plabel('PLabelLocation',30,'FontSize',10)

h = displaym(POline(2)); % coastline only
set(h,'color',0.25*[1,0,0],'LineWidth',0.5)

h = displaym(DNline(2));
set(h,'color',0.25*[1,0,0],'LineWidth',0.5)

axis off
axis tight

hold off

colormap(sc2)
c = colorbar('location','eastoutside');
caxis([-1,1])
set(c,'TickLabelInterpreter','latex', 'Ticks',-1:0.5:1);

set(gcf,'Color','white');
set(gcf,'Renderer','painters');
set(gca,'fontsize',fz);

pdfprint('DCI_R_WD.png','Width',22.5,'Height',12.5,'Position',[2.5,2,16.0,10.5]);
