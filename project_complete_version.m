close all
clear all

%%Note: We did not use user-defined functions in this code,therefore some blocks are 
%repeated for the different cases. In this way every step can be followed in running order, 
%even though this results in the code being very long. It is a way to show all the steps
%and the reasoning behind them. The comments and reasoning are written only here.
%project_functions_version.m does the same thing, but it uses user-defined functions
%to make the code shorter and more readable; it also doesn't include all the comments.

%%Discrimination
%%1.b
X=load('signals.txt'); %creating the X matrix
number_rows=rows(X);
number_columns=columns(X); %useful for rest of the code

dt=2000/(number_columns -1);
%101 time points, it means i have 100 intervals. The max value in the graph is 2000ns.

%Gate location from figure 6, required for integrals later on and gate variation.
t_start=180;
t_intermediate_first=600;
t_end=1880;

nbins=500; %arbitrary, we tried with different values, explained in the presentation.

index_prompt_start=round(t_start/dt)+1;
index_intermediate_gate=round(t_intermediate_first/dt)+1;
index_delayed_end=round(t_end/dt)+1;
%+1 because the first signal is for t=0. round if not multiple of dt, otherwise creates float instead of int.

prompt_interval=(index_prompt_start-1:index_intermediate_gate-1)*dt;
%array=[180,200,..600]; -1 in order to obtain 180 and 600 again
delayed_interval=(index_intermediate_gate-1:index_delayed_end-1)*dt;
%array=[600,...1880]

Integral_prompt=zeros(number_rows,1); %initializing
for i=index_prompt_start:(index_intermediate_gate-1)
  Integral_prompt=Integral_prompt+dt*((X(:,i)+X(:,i+1))*0.5);
endfor
%using trapezoidal approximation for calculating the integral: b*h, where
%b is dt, h is the mean value between two consecutive point
%The error is negligible, and we used this method for all the integrals.

Integral_delayed=zeros(number_rows,1);
for i=index_intermediate_gate:(index_delayed_end-1)
  Integral_delayed=Integral_delayed+dt*((X(:,i)+X(:,i+1))*0.5);
endfor

% definition of the variables required
x=Integral_prompt+Integral_delayed;
y=Integral_delayed;
f=y ./ x;

%graphs
figure;  %Points of measurements
plot(x,y,'.');%'.' it means without line as vector points.
xlabel('x[A.U ns]');
 ylabel('y[A.U ns]');
title('y vs x with gates of the figure[180,600,1880]'); grid on;

figure;
hist(f,nbins);
xlim([0,1]);% to focus on the peaks, exclude signals where f>|1|
xlabel('f');
 ylabel('Occurences');
title('f histogram with gates of the figure'); grid on; 

%%2.b optimization
%idea: find a function score that describes the discrimination and find the gate
% where it is maximum.

intermediate_gate_list= 500:20:1000;  %optimizing only the intermediate gate
%way faster to optimize only one gate(no 3 for nested loops), choice explained in the presentation.

%intermediate_gate_list=820; value obtained from the optimization.

%initializing values that are required other parts.
best_score=-1; %negative value since score could be 0 in some cases
best_gates=[180,600,1880];
best_counts=zeros(nbins,1);
best_bins=[1,1];
best_max=[1,1];
best_fwhm=[1,1];
score_list=zeros(length(intermediate_gate_list),1); %column vector of zeros
f_min=0;
f_max=1;
%arbitrary values, fine enough for the optimized gate, excluding in this way noises that can make f to have negative values or extremely high due to a small absolute value of x(x,y physically should be positive).

bin_width=(f_max-f_min)/nbins; %fixed interval to have fixed bin_width for every case.
centers=zeros(nbins,1);
  for b=1:nbins
        centers(b)=((b-0.5)*bin_width)+f_min; 
  endfor
  %calculating centers of every bin, shifting the start at f_min.
      
  for index_gate=1:length(intermediate_gate_list) 
    t_intermediate=intermediate_gate_list(index_gate);
    index_intermediate=round(t_intermediate/dt)+1;
      %calculating the x,y,f for every intermediate gate.
      int_prompt_optimized=zeros(number_rows,1);
      for i=index_prompt_start:index_intermediate-1
       int_prompt_optimized=int_prompt_optimized+dt*((X(:,i)+X(:,i+1))*0.5);
      endfor 
      
      int_delayed_optimized=zeros(number_rows,1);
      for i=index_intermediate:index_delayed_end-1
       int_delayed_optimized=int_delayed_optimized+dt*((X(:,i)+X(:,i+1))*0.5);
      endfor
      
      x_optimized= int_prompt_optimized+int_delayed_optimized;
      y_optimized=int_delayed_optimized;
      f_optimized=y_optimized ./ x_optimized;
      
      %removing the background problems, same limits as f_min and f_max for coherence.
      f_valid=f_optimized(f_optimized>0&f_optimized<1);
      
      %The idea is to maximize a score value, that depends on the distance of the peaks, and the fwhm(Full Width at Half Maximum ), largely used in nuclear physics, criterion found on internet.
      %First we tried other simpler criteria, but none worked properly, explained
      %in the presentation. Peaks found by seeing which bins have more counts.
    
      %calculating counts for every bin.
      counts=zeros(nbins,1);
      for k=1:length(f_valid)
        val=f_valid(k);
        bin_index=floor((val-f_min)/bin_width) +1; 
        %function floor in order to obtain an integer, index is a integer number.
        if bin_index>nbins
          bin_index=nbins;
        endif
        counts(bin_index)=counts(bin_index)+1;
      endfor
      % now i have the counts for every bin, i need to find the two most populated.
      
      % with  distance between them bigger then a fixed distance, in order not to consider separate peaks two bins that represents the same family of particles.
      min_distance=round(0.08/bin_width);
      
      %finding the max1 and max2
      max1=-1;
      bin_max1=1;
      for b=1:nbins
        if counts(b)>max1
          max1=counts(b);
          bin_max1=b;
        endif
      endfor
      
      max2=-1;
      bin_max2=1;
      for b=1:nbins
        if abs(b-bin_max1)>min_distance
         if counts(b)>max2
          max2=counts(b);
          bin_max2=b;
        endif
       endif
      endfor
      
      %condition on the height of the peaks
      if max2<0.2*max1
        continue;
      endif
      
      % using Full Width at Half Maximum criterion
      
      left1=bin_max1;
      while left1>1&& counts(left1)>max1*0.5
        left1=left1-1;
      endwhile
 
      right1=bin_max1;
      while right1<nbins&& counts(right1)>max1*0.5;
        right1=right1+1;
      endwhile
      
      fwhm1=(right1-left1)*bin_width;
      
      %starting for bin_max1, it finds the leftmost and rightmost bins
      %where the counts are more than half with respect to the counts 
      %of the maximum, then it calculates fwhm.
      
      %same process for the other peak
      left2=bin_max2;
      while left2>1&& counts(left2)>max2*0.5
        left2=left2-1;
      endwhile
      right2=bin_max2;
      while right2<nbins&& counts(right2)>max2*0.5
        right2=right2+1;
      endwhile
      fwhm2=(right2-left2)*bin_width;
      
      %defining the score function
      dist=abs(centers(bin_max2)-centers(bin_max1));
      score=dist/(fwhm1+fwhm2+bin_width);
      %+bin_width to avoid divisions by 0, to take in consideration the error 
      
      %to plot a graph of the score with respect to the gate chosen
      score_list(index_gate)=score;
      
      %best gate is the one with the best score, informations related to best gate
      %useful for calculating pw on the best gate
      if score>best_score
        best_score=score;
        best_gates=[t_start,t_intermediate,t_end];
        best_counts=counts;
        best_bins=[bin_max1,bin_max2];
        best_max=[max1,max2];
        best_fwhm=[fwhm1,fwhm2];
      endif    
    endfor
    
%the same steps as in the first point, this time using the best gate
index_prompt_optimized=round(best_gates(1)/dt)+1;
index_intermediate_optimized=round(best_gates(2)/dt)+1;
index_delayed_optimized=round(best_gates(3)/dt)+1;


integral_best_prompt=zeros(number_rows,1);
for i=index_prompt_optimized:(index_intermediate_optimized-1)
  integral_best_prompt=integral_best_prompt+dt*((X(:,i)+X(:,i+1))*0.5);
endfor

integral_best_delayed=zeros(number_rows,1);
for i=index_intermediate_optimized:(index_delayed_optimized-1)
  integral_best_delayed=integral_best_delayed+dt*((X(:,i)+X(:,i+1))*0.5);
endfor

x_best=integral_best_prompt+integral_best_delayed;
y_best=integral_best_delayed;
f_best=y_best ./ x_best;

%Observation:f_best can be negative, we used f_optimized only for the calculation
%of the best gate, in order to have a better estimation of fwhm's, but in the graphs we want to represent all the signals

%optimized graphs
 figure;
 hist(f_best,nbins);
 xlim([-0.4,0.6]);% to focus on the peaks, f values beyond \pm 1 possible, explained in presentation
 xlabel('f');
 ylabel('Occurences');
title('f hist with optimized gate'); grid on; 
 
 figure;
 plot(x_best,y_best,'.');
 xlabel('x[A.U ns]');
 ylabel('y[A.U ns]');
title('y vs x with optimized gate'); grid on;
 
 printf("Best gates: %d, %d, %d \n", best_gates(1), best_gates(2), best_gates(3));
 
%graph to show the score of each gate
 figure;
 plot(intermediate_gate_list,score_list,'o-');
  xlabel('intermediate gate[ns]');
 ylabel('score');
title('score related to the gate'); grid on;
 
 %%third part
 
 %simplest approach:
 %calculating the number of events around the minimum, within 1-bin radius and
 %the total events within the two maximum
 
 b_start=min(best_bins(1),best_bins(2));
 b_end=max(best_bins(1),best_bins(2));
 
 %for initialization
 min_value=best_counts(b_start);
 b_min=b_start;
 n_events=0;
 
 for b=b_start:b_end
   n_events=n_events+best_counts(b);
   if best_counts(b)<min_value
     b_min=b;
     min_value=best_counts(b);
   endif
 endfor
%now i know the total occurences within the two maximum, and the bin inside with the minimum counts

%counting the occurences in the vicinity of the minimum
 n_events_minimum=0;
 
 for b=max(1,b_min-1):min(nbins,b_min+1)
   n_events_minimum=n_events_minimum+best_counts(b);
 endfor
 
 % calculating pw as the ratio of n_events_minimum and n_events
 pw_simple=n_events_minimum/n_events;
 printf("Simple pw: %g \n",pw_simple)
 
 %%third part, using gaussian approximation
 %Idea: approximate the two peaks as gaussian distribution, then find the number of events after(photons) or before(neutrons) over a f_threshold, defined as the value of the center of the b_min.
 % To show they have similar order of magnitude.
 
 mu=[centers(best_bins(1)),centers(best_bins(2))];
 sigma=best_fwhm/2.355; %formula found on internet
 % 1x2 vectors, i have two peaks, then two gaussian
 
 %initialization
 total_photon=0;
 wrong_photon=0;
 total_neutron=0;
 wrong_neutron=0;
 
 %defining the f_threshold
 f_threshold=centers(b_min);
 
 %f_neutrons > f_photons
 if mu(1)>mu(2)
   index_neutron=1;
   index_photon=2;
 else
   index_neutron=2;
   index_photon=1;
 endif
 
 for b=1:nbins
  gaussian=best_max .* exp(-(centers(b)-mu).^2 ./ (2*(sigma.^2)));
  total_neutron=total_neutron+gaussian(index_neutron);
  total_photon=total_photon+gaussian(index_photon);
  %Observation: it's an approximation, in this way actually i can have more or less
  %signals than the data.
  
  if centers(b)>f_threshold
    wrong_photon=wrong_photon+gaussian(index_photon);
  endif
  if centers(b)<f_threshold
    wrong_neutron=wrong_neutron+gaussian(index_neutron);
  endif
  endfor
  pw_gauss=(wrong_photon+wrong_neutron)/(total_neutron+total_photon);
 printf("Gaussian pw: %g \n",pw_gauss)
 
 %Observation: It's a good way if you want a rough estimation, however it has also many limits. Explained better in the presentation.
 
 %PCA part!
%Encoding for PCA

column_mean=mean(X);
Matrix_mean= repmat(column_mean,number_rows,1);
X_centered= X-Matrix_mean;
V_centered=(X_centered'*X_centered)/(number_rows-1);
[E,D]=eig(V_centered);
[I_p, index_eig]=sort(diag(D),'descend');
E=E(:,index_eig);

%%Applications
%1st: finding a signal that represents a neutron and a photon
index_neutron_signal=0;
index_photon_signal=0;
for n=1:number_rows
  if f_best(n)<f_threshold-0.03 &&x_best(n)>1e6
    index_photon_signal=n;
  endif
  if f_best(n)>f_threshold+0.03 &&x_best(n)>1e6
    index_neutron_signal=n;
  endif
  %to avoid wrongly classified particles, so by taking "typical" signals and using high energy, to reduce background problems.
    
  % after finding a signal, i want to interrupt the loop
  if index_neutron_signal>0 && index_photon_signal>0
    break;
  endif
endfor

%initialization
signal_index_list=[index_neutron_signal, index_photon_signal];
time_array=[0:(number_columns-1)]*dt;
principal_components_list=[1,2,3,4,5,7,10,15,20,30,50,75,101];%arbitrary
compression_fraction_list=zeros(length(principal_components_list),1);

figure;
subplot(2,2,1);
plot(time_array,X(signal_index_list(1),:),'k'); hold on;
legend1={"Original"};
%'k'=black, hold on in order to plot more curves on the same canva

subplot(2,2,2);
plot(time_array,X(signal_index_list(2),:),'k'); hold on;
legend2={"Original"};

subplot(2,2,3); hold on;
legend3={};

subplot(2,2,4); hold on;
legend4={};

%the errors are normalized with respect to the max amplitude and not point-by-point because we have impulsive signals.
max_neutron_amplitude=max(X(signal_index_list(1),:));
max_photon_amplitude=max(X(signal_index_list(2),:));

X_recovered_list=zeros(number_rows,number_columns,length(principal_components_list));
for index_p=1:length(principal_components_list)
  n_components=principal_components_list(index_p);
  P=X_centered*E(:,1:n_components);
  X_recovered=P*E(:,1:n_components)'+Matrix_mean;
  X_recovered_list(:,:,index_p)=X_recovered;
  %%compression parameter
  compression_fraction_list(index_p)=n_components/number_columns;
  printf("Compression fraction: p= %d -> %g \n", n_components, compression_fraction_list(index_p));
  
  %drawing less lines in order to make the figure readable
  if any(principal_components_list(index_p)==[1,2,3,10])
  
  subplot(2,2,1);
  plot(time_array,X_recovered(signal_index_list(1),:));
  legend1{end+1}=sprintf('p=%d',n_components);
  
  subplot(2,2,2);
  plot(time_array,X_recovered(signal_index_list(2),:));
  legend2{end+1}=sprintf('p=%d',n_components);
  
  %calculating the percentage of error between X and X_recovered
  error_neutron_percent=100*(X(signal_index_list(1),:)-X_recovered(signal_index_list(1),:))/max_neutron_amplitude;
  error_photon_percent=100*(X(signal_index_list(2),:)-X_recovered(signal_index_list(2),:))/max_photon_amplitude;
  
   subplot(2,2,3);
  plot(time_array,error_neutron_percent);
  legend3{end+1}=sprintf('p=%d',n_components);
   subplot(2,2,4);
  plot(time_array,error_photon_percent);
  legend4{end+1}=sprintf('p=%d',n_components);
  endif
  
endfor
subplot(2,2,1);
 xlabel('time[ns]');
 ylabel('Amplitude[A.U]');
title('Neutron signal reconstruction'); grid on;
legend(legend1); 

subplot(2,2,2);
 xlabel('time[ns]');
 ylabel('Amplitude[A.U]');
title('Photon signal reconstruction'); grid on;
legend(legend2);

subplot(2,2,3);
 xlabel('time[ns]');
 ylabel('Error[% of peak]');
title('Neutron signal error'); grid on;
h3=legend(legend3);
set(h3,'position',[0.36,0.36,0.07,0.07]); %otherwise it covers the lines

subplot(2,2,4);
 xlabel('time[ns]');
 ylabel('Error[% of peak]');
title('Photon signal error'); grid on;
legend(legend4);

%pw as function of the information and signal compression

%Calculation of the total information
I_tot=0;
for i=1:length(I_p)
  I_tot=I_tot+I_p(i);
endfor


%Calculation of the partial information (p)
I_trans_list=zeros(length(principal_components_list),1);
for index_p=1:length(principal_components_list)
  for i=1:principal_components_list(index_p);
    I_trans_list(index_p)=I_trans_list(index_p)+I_p(i);
   endfor
 endfor
 I_ratio_list=I_trans_list ./ I_tot;
 
 %Calculation of pw for different p, same method used before.
 %X->X_rec, so different signals, but same f_threshold and gates
 
 f_rec_list=zeros(number_rows,length(principal_components_list));
 pw_gauss_list=NaN(length(principal_components_list),1); %initialized with NaN in order not to have fake zeros.
 for index_p=1:length(principal_components_list)
   X_current_rec=X_recovered_list(:,:,index_p);
   
   Integral_prompt_rec=zeros(number_rows,1);
    for i=index_prompt_optimized:index_intermediate_optimized-1
    Integral_prompt_rec=Integral_prompt_rec+dt*((X_current_rec(:,i)+X_current_rec(:,i+1))*0.5);
  endfor
  
    Integral_delayed_rec=zeros(number_rows,1);
    for i=index_intermediate_optimized:(index_delayed_optimized-1)
    Integral_delayed_rec=Integral_delayed_rec+dt*((X_current_rec(:,i)+X_current_rec(:,i+1))*0.5);
  endfor
   x_rec=Integral_prompt_rec+Integral_delayed_rec;
   y_rec=Integral_delayed_rec;
   f_rec=y_rec ./ x_rec;
   f_rec_list(:,index_p)=f_rec;
   
   f_valid_rec=f_rec(f_rec>0&f_rec<1);

      counts_rec=zeros(nbins,1);
      for k=1:length(f_valid_rec)
        val_rec=f_valid_rec(k);
        bin_index_rec=floor((val_rec-f_min)/bin_width) +1; 
        if bin_index_rec>nbins
          bin_index_rec=nbins;
        endif
        counts_rec(bin_index_rec)=counts_rec(bin_index_rec)+1;
      endfor
          
      min_distance_rec=round(0.08/bin_width);
      max1_rec=-1;
      bin_max1_rec=1;
      for b=1:nbins
        if counts_rec(b)>max1_rec
          max1_rec=counts_rec(b);
          bin_max1_rec=b;
        endif
      endfor
      
      max2_rec=-1;
      bin_max2_rec=1;
      for b=1:nbins
        if abs(b-bin_max1_rec)>min_distance_rec
         if counts_rec(b)>max2_rec
          max2_rec=counts_rec(b);
          bin_max2_rec=b;
        endif
       endif
      endfor
      
      if max2_rec<0.2*max1_rec
        continue;
      endif
      
      left1_rec=bin_max1_rec;
      while left1_rec>1&& counts_rec(left1_rec)>max1_rec*0.5
        left1_rec=left1_rec-1;
      endwhile
 
      right1_rec=bin_max1_rec;
      while right1_rec<nbins&& counts_rec(right1_rec)>max1_rec*0.5;
        right1_rec=right1_rec+1;
      endwhile
      
      fwhm1_rec=(right1_rec-left1_rec)*bin_width;

      left2_rec=bin_max2_rec;
      while left2_rec>1&& counts_rec(left2_rec)>max2_rec*0.5
        left2_rec=left2_rec-1;
      endwhile
      right2_rec=bin_max2_rec;
      while right2_rec<nbins&& counts_rec(right2_rec)>max2_rec*0.5
        right2_rec=right2_rec+1;
      endwhile
      fwhm2_rec=(right2_rec-left2_rec)*bin_width;
      
      mu_rec=[centers(bin_max1_rec),centers(bin_max2_rec)];
      sigma_rec=[fwhm1_rec,fwhm2_rec]/2.355; 
      best_max_rec=[max1_rec,max2_rec];

 total_photon_rec=0;
 wrong_photon_rec=0;
 total_neutron_rec=0;
 wrong_neutron_rec=0;
 
 if mu_rec(1)>mu_rec(2)
   index_neutron_rec=1;
   index_photon_rec=2;
 else
   index_neutron_rec=2;
   index_photon_rec=1;
 endif
 
 for b=1:nbins
  gaussian_rec=best_max_rec.* exp(-(centers(b)-mu_rec).^2 ./ (2*(sigma_rec.^2)));
  total_neutron_rec=total_neutron_rec+gaussian_rec(index_neutron_rec);
  total_photon_rec=total_photon_rec+gaussian_rec(index_photon_rec);
  
  if centers(b)>f_threshold
    wrong_photon_rec=wrong_photon_rec+gaussian_rec(index_photon_rec);
  endif
  if centers(b)<f_threshold
    wrong_neutron_rec=wrong_neutron_rec+gaussian_rec(index_neutron_rec);
  endif
  endfor
  pw_gauss_p=(wrong_photon_rec+wrong_neutron_rec)/(total_neutron_rec+total_photon_rec);
  pw_gauss_list(index_p)=pw_gauss_p;
endfor
 for i=1:length(pw_gauss_list)
  printf("pw_%d: %g \n", principal_components_list(i), pw_gauss_list(i));
 endfor
%ending of calculating pw for every p in the list

%drawing histograms to compare them, seeing their form with different p. Comments
% in the presentation.

p_histogram_list=[1,2,3,10,30,101];
figure;
for k=1:length(p_histogram_list)
  for index_p=1:length(principal_components_list)
    if principal_components_list(index_p)==p_histogram_list(k)
      subplot(2,3,k);
       hist(f_rec_list(:,index_p), nbins);
       xlim([-0.4,0.6]);
       xlabel(sprintf('f rec with p=%d', p_histogram_list(k)));
       ylabel('Occurences');
       title(sprintf('histogram for p=%d', p_histogram_list(k))); grid on;
     endif
   endfor
 endfor
 %Observation: occurences are not comparable, since the width of the bins is
 %different, histograms are used to compare the shape of the distribution of f
 
 %graphs pw_p vs compression_parameter
 figure;
    plot(compression_fraction_list, pw_gauss_list,'o');
    xlabel('Compression parameter');
       ylabel('Pw');
       title('Pw vs compression parameter'); grid on;
        
  %graphs pw_p vs I_ratio
  figure;
  plot(I_ratio_list,pw_gauss_list,'o');
  xlim([0.9982 1.0001])
    xlabel('Information ratio I_{ratio}');
       ylabel('Pw');
       title('Pw vs I_{ratio}'); grid on;
       
    %graphs pw_p vs information lost
    %to see better the dependence
    condition=(1-I_ratio_list)>0 ; %p=101 retains all the infomation, 0 cannot be shown on a log axis
  figure;
  semilogx(1-I_ratio_list(condition),pw_gauss_list(condition),'o');
  set(gca,'XDir','reverse'); %more information on the right
    xlabel('Information lost 1-I_{ratio}');
       ylabel('Pw');
       title('Pw vs information lost'); grid on;
     
       
 %Observation: pw is not monotonous. Fluctuations are present also between points
 %with almost the same information, they are probably due to estimation method in the
 %computation of pw_gaussian. It has limits.
       
 %Normalise so signal differ in shape only, same structure as encoding algorithm
%Loking at the plot from the histograms, we see that photons and neutrons differ in their signal shape at higher energies (neutrons have a large tail, photons dont, so their shape differs. Problem is the energy, as photons have higher amplitudes
%PC1 goes along the line of the most deviation(biggest contribution of deviation, after sorting it is definetly number one in the Matrix), it therefore discriminates between the biggest differences from the mean
X_normal=X ./ x_best;
mean_normal=mean(X_normal);
Matrix_mean_normal=repmat(mean_normal,number_rows,1);
X_normal_cen=X_normal - Matrix_mean_normal;
V_normal=(X_normal_cen' * X_normal_cen) / (number_rows - 1);
[E_normal, D_normal]=eig(V_normal);
[I_p_normal, id_eig_norm]=sort(diag(D_normal), 'descend');
E_normal=E_normal(:, id_eig_norm);

colors = {'r','b','g'};

figure; hold on;
plot(time_array, X_normal(signal_index_list(1),:), 'color', 'm');
plot(time_array, X_normal(signal_index_list(2),:), 'color','c');
plot(time_array, mean_normal, 'k');
for k = 1:3
plot(time_array, mean_normal + sqrt(I_p_normal(k))*E_normal(:,k)',colors{k});
endfor
xlabel('time');
ylabel('Normalised Amplitude');
title('Normalised example signals, mean of signal and PCn on top of mean');
legend({'Neutron','Photon','Mean','PC1','PC2','PC3'}); grid on;
 
%discrimination without gates
P_normal=X_normal_cen*E_normal(:,1:2);
figure;
hist(P_normal(:,1),nbins);
xlim([-0.006 0.004])
xlabel('P_1');
ylabel('Occurences');
title('Histogram of the first principal variable'); grid on;
  
%Observation: without using gates, P_1 shows two populations with a separation comparable
%to that obtained with the optimized gate 
 

 
     
   

      
      
     
      
          
          
       
  
        
      


