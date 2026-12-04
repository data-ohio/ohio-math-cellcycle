% time-series data from a yeast experiment that appeared in Hypotheses in
% Life Sciences vol 1(3) (2011),  71-84. The yeast was CEN PK
Tminutes = (0:15:390);  % 15 minute time steps. 
Thours = Tminutes/60; % Will use hours as the unit of time.
Density = [3.64 3.56 3.48 3.44 3.35 3.28 3.47 3.50 3.47 3.81 3.94 3.90 3.80 3.76 3.63 3.50 3.38 3.26 3.32 3.49 3.46 3.69 3.74 3.88 3.78 3.73 3.59]'*10^8;
DensErr = (10^4)*[364 385 310 394 406 466 478 521 498 874 913 902 651 602 543 432 411 472 507 536 541 429 380 310 398 357 212]
BudIdx = [ .1797 .3621 .4513 .4386 .4299 .3426 .3585 .2692 .2321 .1667 .1130 .0841 .1574 .1909 .3276 .3917 .4636 .4444 .4322 .3190 .2982 .2478 .2018 .1339 .1532 .1714 .2477]';
BudIdxErr = [ .03 .02 .02 .02 .02 .02 .03 .04 .03 .02 .03 .01 .02 .02 .02 .01 .03 .01 .03 .01 .01 .01 .01 .03 .01 .02 .02] 
DO2data = readmatrix('DO2.xlsx');
t = 0:12/60:390;
o = DO2data(:,2)/100;
mu = 0.088;
tstar = 3.25;
figure
yyaxis left
errorbar(Tminutes,BudIdx,BudIdxErr,'bd-')
xlabel('minutes')
ylabel('fraction budded/DO2')
ylim([0 .7])
hold on
yyaxis right
errorbar(Tminutes,Density,DensErr,'r*-')
ylabel('cells/mL')
ylim([3.2E8 4.2E8])
yyaxis left
plot(t',o,'--','color',[0 .6 0])
legend('Bud Idx','DO_2','Density','location','northwest')
hold off

% PrepData
%     n = 3;  % n-1 is the number of interpoating points between each original point
%     m = 1;  % number of smoothing steps
%     % Interpolate
%     [T_intrp, D_intrp] = interpolatedata(Tminutes,Density,n);
%     [T_intrp, B_intrp] = interpolatedata(Tminutes,BudIdx,n);
%     % Smooth
%     Dsm = smoothdata(D_intrp,m);  % smooth density data
%     BIsm = smoothdata(B_intrp,m);    % smooth bud index data
%     Budded = Dsm.*BIsm;  
% % plot data
% figure
% plot(Tminutes,Density,'r*',T_intrp,Dsm,'k-')
% figure
% plot(Tminutes,BudIdx,'bd',T_intrp,BIsm,'k-')