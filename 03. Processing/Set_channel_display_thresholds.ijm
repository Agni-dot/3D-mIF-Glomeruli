// Display-only settings for an 8-bit stack. Keeps the channel colours and pixel values.
requires("1.54");
if (nImages==0 || bitDepth()!=8) exit("Select an 8-bit stack.");
getDimensions(w,h,channels,z,t);
Stack.getPosition(originalChannel,originalZ,originalT);
if (channels>1) Stack.setDisplayMode("composite");
lo=newArray(channels); hi=newArray(channels);
for (c=1;c<=channels;c++){
    Stack.setPosition(c,originalZ,originalT); getMinAndMax(a,b); lo[c-1]=a; hi[c-1]=b;
}
Stack.setPosition(originalChannel,originalZ,originalT);
Dialog.create("Channel display thresholds");
for (c=1;c<=channels;c++){
    Dialog.addNumber("Lower_C"+c,lo[c-1]);
    Dialog.addNumber("Upper_C"+c,hi[c-1]);
}
Dialog.show();
for (i=0;i<channels;i++){
    lo[i]=Dialog.getNumber(); hi[i]=Dialog.getNumber();
    if (isNaN(lo[i]) || isNaN(hi[i]) || lo[i]<0 || hi[i]>255 || lo[i]>=hi[i])
        exit("Each lower limit must be below its upper limit and both must be in the range 0 to 255.");
}
for (c=1;c<=channels;c++){ Stack.setPosition(c,originalZ,originalT); setMinAndMax(lo[c-1],hi[c-1]); }
Stack.setPosition(originalChannel,originalZ,originalT);
