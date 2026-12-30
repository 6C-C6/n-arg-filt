# n-arg-filt
锟斤拷锟斤拷

## This is a program that could reverse the disortion effect info in [filtered]

### test_new.m
__It may takes a whole day to run, be patient__  
To start with gather all the frames, you may use ffmpeg to extract the frames.  
Run `ffmpeg -i "./filtered.mp4" "./filtered/f%04d.png"`, it will have 2565 frames with a total size of about 1.5GB.  

If you're in the initial run, enable init--init part; change the code to start with certain image, if you know what you're doing!  

To resume from a certain run, disabe init--init part,keep run_index, let shifts=prev_shifts and tar_img=prev_tar_img, then start the program.  

To finish the rest, let detRest=true, enable init--init and start.  

For each line in one frame, __shifts__ has 2 values, it represents the shift pixels from the original image to this line, 
like `img[n,line]=shift(tar_img[line],shifts[line][first][n])+shift(tar_img[line],shifts[line][second][n])`.  
Without futher analysis, this 2 values can't be distingushed from each other, i.e. change first to second doesn't matter.  

### multi_harm_reveal.m
Just need <1min to run.  
Start from importing **shifts** above.  

This program will trace the base frequency line with a resolution more than FFT can do, based on those harmonics.  

Result is **ft_freqs**, saved as **fine_tuned_revealed_frequencies.csv**.  


### test_new_keys.m
Same usage as __test_new.m__, but this one will have better result.  
Run `ffmpeg -hide_banner -i './Filtered.mp4' -vf "showinfo" -f null - 2>&1 |  Select-String "type:I" |  ForEach-Object { if ($_ -match 'n:\s*(\d+)') { $matches[1] } } | Out-File -FilePath keyframes.txt` to extract the table of I frames' index, starting from 0.  
tbd..  

### det_others.m
Use the **shifts** data and **fq_tune** tuned freq track, to find the exact pool of shifting values, with 256 entry.  
