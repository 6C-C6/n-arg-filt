- video general:  
`ffprobe -hide_banner "Filtered.mp4"`  
h264, 29.97fps, 1920x1080, 1:25.59  

- seperate into frames, stastics:  
2565 frames total  
horizontal 392-1529, 1138x1080, $1136?=2^4*71$  
normal avg intensity inside 1136x1080: $0.5470\pm 0.004$  
initial intensity modifier: (f-1)/188, $r^2>1-1.1e^{-4}$, for f1-189  

- analyze single normal frame:  
each line formed with 3 sections of brightness  

- analyze single ex frame:  
f455-559,924-952,1451-1590  
section boundary repeat every 2 lines  

- __hypothesis__:  
each line formed by 2 shifted images with 50% opacity  

- ex frame odd/even:  
clearly 2 shifted image  
cut into 2 shift pairs  
stable cut boundary 100,612  
moving cut boundary 356-0.066\*(f-1), 868-0.066\*(f-1)  

- __get shift values and original image with ML__  

- run FFT on _shifts_  
f2546-2565: no freq change, but have a base-freq phase shift of about 1/29 circle/frame  
ex frames: only 0 and fs/2 lines  
significant FFT lines with multiple harmonics and shifting freq  

- track base freq line  

- base freq phase matching  
ph=fb(m,x-n)+a\*m, in cycles  
single peak, $a=-0.033\pm 0.002$, $n=-160\pm 20$  
about 1/30 cycle delay on phase for each frame  

- arrange ex frames at 15f/row  
thumbnail almost repeat every 15f  
odd/even line switch between rows  
