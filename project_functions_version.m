1;

close all
clear all

%%Note: user-defined functions, made them to make the code readable and without comments 
%The code does the same thing as project_complete_version.m,
%where all the reasoning can be seen.

%% FUNCTIONS

%Computing the integral
function Integral = compute_integral(X, starting_gate, ending_gate, dt)
  Integral=zeros(rows(X),1);
  for i=starting_gate:(ending_gate-1)
    Integral=Integral+dt*((X(:,i)+X(:,i+1))*0.5);
  endfor
endfunction

%Computing the counts in every bin
function counts = compute_counts(f_valid, nbins, f_min, bin_width)
  counts=zeros(nbins,1);
  for k=1:length(f_valid)
    val=f_valid(k);
    bin_index=floor((val-f_min)/bin_width) +1;
    if bin_index>nbins
      bin_index=nbins;
    endif
    counts(bin_index)=counts(bin_index)+1;
  endfor
endfunction

%Finding the two maxima
function [max1, bin_max1, max2, bin_max2] = find_two_maxima(counts, min_distance)
  nbins=length(counts);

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
endfunction

%Computing the fwhm
function fwhm = compute_fwhm(counts, bin_max, max_value, bin_width)
  nbins=length(counts);

  left=bin_max;
  while left>1&& counts(left)>max_value*0.5
    left=left-1;
  endwhile

  right=bin_max;
  while right<nbins&& counts(right)>max_value*0.5
    right=right+1;
  endwhile

  fwhm=(right-left)*bin_width;
endfunction

%Computing pw_gaussian
function pw = pw_gaussian(centers, amplitudes, mu, sigma, f_threshold)
  nbins=length(centers);

  total_photon=0;
  wrong_photon=0;
  total_neutron=0;
  wrong_neutron=0;

  if mu(1)>mu(2)
    index_neutron=1;
    index_photon=2;
  else
    index_neutron=2;
    index_photon=1;
  endif

  for b=1:nbins
    gaussian=amplitudes .* exp(-(centers(b)-mu).^2 ./ (2*(sigma.^2)));
    total_neutron=total_neutron+gaussian(index_neutron);
    total_photon=total_photon+gaussian(index_photon);

    if centers(b)>f_threshold
      wrong_photon=wrong_photon+gaussian(index_photon);
    endif
    if centers(b)<f_threshold
      wrong_neutron=wrong_neutron+gaussian(index_neutron);
    endif
  endfor
  pw=(wrong_photon+wrong_neutron)/(total_neutron+total_photon);
endfunction

%PCA function 
function [E,I_p,X_centered, Matrix_mean]=pca_encoder(X)
number_rows=rows(X);
column_mean=mean(X);
Matrix_mean= repmat(column_mean,number_rows,1);
X_centered= X-Matrix_mean;
V_centered=(X_centered'*X_centered)/(number_rows-1);
[E,D]=eig(V_centered);
[I_p, index_eig]=sort(diag(D),'descend');
E=E(:,index_eig);
endfunction

%% MAIN CODE

X=load('signals.txt');
number_rows=rows(X);
number_columns=columns(X);

dt=2000/(number_columns -1);

t_start=180;
t_intermediate_first=600;
t_end=1880;

nbins=500;

index_prompt_start=round(t_start/dt)+1;
index_intermediate_gate=round(t_intermediate_first/dt)+1;
index_delayed_end=round(t_end/dt)+1;

prompt_interval=(index_prompt_start-1:index_intermediate_gate-1)*dt;
delayed_interval=(index_intermediate_gate-1:index_delayed_end-1)*dt;

Integral_prompt=compute_integral(X,index_prompt_start,index_intermediate_gate,dt);
Integral_delayed=compute_integral(X,index_intermediate_gate,index_delayed_end,dt);

x=Integral_prompt+Integral_delayed;
y=Integral_delayed;
f=y ./ x;

figure;
plot(x,y,'.');
xlabel('x[A.U ns]');
 ylabel('y[A.U ns]');
title('y vs x with gates of the figure[180,600,1880]'); grid on;

figure;
hist(f,nbins);
xlim([0,1]);
xlabel('f');
 ylabel('Occurences');
title('f histogram with gates of the figure'); grid on; 

intermediate_gate_list= 500:20:1000;

best_score=-1;
best_gates=[180,600,1880];
best_counts=zeros(nbins,1);
best_bins=[1,1];
best_max=[1,1];
best_fwhm=[1,1];
score_list=zeros(length(intermediate_gate_list),1);
f_min=0;
f_max=1;

bin_width=(f_max-f_min)/nbins;
centers=zeros(nbins,1);
  for b=1:nbins
        centers(b)=((b-0.5)*bin_width)+f_min; 
  endfor
      
  for index_gate=1:length(intermediate_gate_list) 
    t_intermediate=intermediate_gate_list(index_gate);
    index_intermediate=round(t_intermediate/dt)+1;
      int_prompt_optimized=compute_integral(X,index_prompt_start,index_intermediate,dt);
      int_delayed_optimized=compute_integral(X,index_intermediate,index_delayed_end,dt);
      
      x_optimized= int_prompt_optimized+int_delayed_optimized;
      y_optimized=int_delayed_optimized;
      f_optimized=y_optimized ./ x_optimized;
      
      f_valid=f_optimized(f_optimized>0&f_optimized<1);
      
      counts=compute_counts(f_valid,nbins,f_min,bin_width);
      
      min_distance=round(0.08/bin_width);
      
      [max1,bin_max1,max2,bin_max2]=find_two_maxima(counts,min_distance);
      
      if max2<0.2*max1
        continue;
      endif
      
      fwhm1=compute_fwhm(counts,bin_max1,max1,bin_width);
      fwhm2=compute_fwhm(counts,bin_max2,max2,bin_width);

      dist=abs(centers(bin_max2)-centers(bin_max1));
      score=dist/(fwhm1+fwhm2+bin_width);

      score_list(index_gate)=score;
      
      if score>best_score
        best_score=score;
        best_gates=[t_start,t_intermediate,t_end];
        best_counts=counts;
        best_bins=[bin_max1,bin_max2];
        best_max=[max1,max2];
        best_fwhm=[fwhm1,fwhm2];
      endif    
    endfor
    

index_prompt_optimized=round(best_gates(1)/dt)+1;
index_intermediate_optimized=round(best_gates(2)/dt)+1;
index_delayed_optimized=round(best_gates(3)/dt)+1;

integral_best_prompt=compute_integral(X,index_prompt_optimized,index_intermediate_optimized,dt);
integral_best_delayed=compute_integral(X,index_intermediate_optimized,index_delayed_optimized,dt);

x_best=integral_best_prompt+integral_best_delayed;
y_best=integral_best_delayed;
f_best=y_best ./ x_best;

 figure;
 hist(f_best,nbins);
 xlim([-0.4,0.6]);
 xlabel('f');
 ylabel('Occurences');
title('f hist with optimized gate'); grid on; 
 
 figure;
 plot(x_best,y_best,'.');
 xlabel('x[A.U ns]');
 ylabel('y[A.U ns]');
title('y vs x with optimized gate'); grid on;
 
 printf("Best gates: %d, %d, %d \n", best_gates(1), best_gates(2), best_gates(3));
 
 figure;
 plot(intermediate_gate_list,score_list,'o-');
  xlabel('intermediate gate[ns]');
 ylabel('score');
title('score related to the gate'); grid on;

 b_start=min(best_bins(1),best_bins(2));
 b_end=max(best_bins(1),best_bins(2));
 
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

 n_events_minimum=0;
 
 for b=max(1,b_min-1):min(nbins,b_min+1)
   n_events_minimum=n_events_minimum+best_counts(b);
 endfor
 
 pw_simple=n_events_minimum/n_events;
 printf("Simple pw: %g \n",pw_simple)
 
 mu=[centers(best_bins(1)),centers(best_bins(2))];
 sigma=best_fwhm/2.355; 
 
 f_threshold=centers(b_min);
 
 pw_gauss=pw_gaussian(centers,best_max,mu,sigma,f_threshold);
 printf("Gaussian pw: %g \n",pw_gauss)
 
 [E,I_p,X_centered, Matrix_mean]=pca_encoder(X);
 
index_neutron_signal=0;
index_photon_signal=0;
for n=1:number_rows
  if f_best(n)<f_threshold-0.03 &&x_best(n)>1e6
    index_photon_signal=n;
  endif
  if f_best(n)>f_threshold+0.03 &&x_best(n)>1e6
    index_neutron_signal=n;
  endif
  
  if index_neutron_signal>0 && index_photon_signal>0
    break;
  endif
endfor

signal_index_list=[index_neutron_signal, index_photon_signal];
time_array=[0:(number_columns-1)]*dt;
principal_components_list=[1,2,3,4,5,7,10,15,20,30,50,75,101];
compression_fraction_list=zeros(length(principal_components_list),1);

figure;
subplot(2,2,1);
plot(time_array,X(signal_index_list(1),:),'k'); hold on;
legend1={"Original"};

subplot(2,2,2);
plot(time_array,X(signal_index_list(2),:),'k'); hold on;
legend2={"Original"};

subplot(2,2,3); hold on;
legend3={};

subplot(2,2,4); hold on;
legend4={};

max_neutron_amplitude=max(X(signal_index_list(1),:));
max_photon_amplitude=max(X(signal_index_list(2),:));

X_recovered_list=zeros(number_rows,number_columns,length(principal_components_list));
for index_p=1:length(principal_components_list)
  n_components=principal_components_list(index_p);
  P=X_centered*E(:,1:n_components);
  X_recovered=P*E(:,1:n_components)'+Matrix_mean;
  X_recovered_list(:,:,index_p)=X_recovered;
  
  compression_fraction_list(index_p)=n_components/number_columns;
  printf("Compression fraction: p= %d -> %g \n", n_components, compression_fraction_list(index_p));
  
  if any(principal_components_list(index_p)==[1,2,3,10])
  
  subplot(2,2,1);
  plot(time_array,X_recovered(signal_index_list(1),:));
  legend1{end+1}=sprintf('p=%d',n_components);
  
  subplot(2,2,2);
  plot(time_array,X_recovered(signal_index_list(2),:));
  legend2{end+1}=sprintf('p=%d',n_components);
  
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
set(h3,'position',[0.36,0.36,0.07,0.07]);

subplot(2,2,4);
 xlabel('time[ns]');
 ylabel('Error[% of peak]');
title('Photon signal error'); grid on;
legend(legend4);

I_tot=0;
for i=1:length(I_p)
  I_tot=I_tot+I_p(i);
endfor

I_trans_list=zeros(length(principal_components_list),1);
for index_p=1:length(principal_components_list)
  for i=1:principal_components_list(index_p);
    I_trans_list(index_p)=I_trans_list(index_p)+I_p(i);
   endfor
 endfor
 I_ratio_list=I_trans_list ./ I_tot;

 f_rec_list=zeros(number_rows,length(principal_components_list));
 pw_gauss_list=NaN(length(principal_components_list),1);
 for index_p=1:length(principal_components_list)
   X_current_rec=X_recovered_list(:,:,index_p);

   Integral_prompt_rec=compute_integral(X_current_rec,index_prompt_optimized,index_intermediate_optimized,dt);
   Integral_delayed_rec=compute_integral(X_current_rec,index_intermediate_optimized,index_delayed_optimized,dt);
   x_rec=Integral_prompt_rec+Integral_delayed_rec;
   y_rec=Integral_delayed_rec;
   f_rec=y_rec ./ x_rec;
   f_rec_list(:,index_p)=f_rec;

   f_valid_rec=f_rec(f_rec>0&f_rec<1);

   counts_rec=compute_counts(f_valid_rec,nbins,f_min,bin_width);

   min_distance_rec=round(0.08/bin_width);
   [max1_rec,bin_max1_rec,max2_rec,bin_max2_rec]=find_two_maxima(counts_rec,min_distance_rec);

   if max2_rec<0.2*max1_rec
     continue;
   endif

   fwhm1_rec=compute_fwhm(counts_rec,bin_max1_rec,max1_rec,bin_width);
   fwhm2_rec=compute_fwhm(counts_rec,bin_max2_rec,max2_rec,bin_width);

   mu_rec=[centers(bin_max1_rec),centers(bin_max2_rec)];
   sigma_rec=[fwhm1_rec,fwhm2_rec]/2.355;
   best_max_rec=[max1_rec,max2_rec];

   pw_gauss_p=pw_gaussian(centers,best_max_rec,mu_rec,sigma_rec,f_threshold);
   pw_gauss_list(index_p)=pw_gauss_p;
endfor
 for i=1:length(pw_gauss_list)
  printf("pw_%d: %g \n", principal_components_list(i), pw_gauss_list(i));
 endfor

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

 figure;
    plot(compression_fraction_list, pw_gauss_list,'o');
    xlabel('Compression parameter');
       ylabel('Pw');
       title('Pw vs compression parameter'); grid on;

  figure;
  plot(I_ratio_list,pw_gauss_list,'o');
  xlim([0.9982 1.0001])
    xlabel('Information ratio I_{ratio}');
       ylabel('Pw');
       title('Pw vs I_{ratio}'); grid on;

    condition=(1-I_ratio_list)>0 ; 
  figure;
  semilogx(1-I_ratio_list(condition),pw_gauss_list(condition),'o');
  set(gca,'XDir','reverse');
    xlabel('Information lost 1-I_{ratio}');
       ylabel('Pw');
       title('Pw vs information lost'); grid on;

X_normal=X ./ x_best;
mean_normal=mean(X_normal);
[E_normal,I_p_normal,X_normal_cen, Matrix_mean_normal]=pca_encoder(X_normal);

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
 
P_normal=X_normal_cen*E_normal(:,1:2);
figure;
hist(P_normal(:,1),nbins);
xlim([-0.006 0.004])
xlabel('P_1');
ylabel('Occurences');
title('Histogram of the first principal variable'); grid on;