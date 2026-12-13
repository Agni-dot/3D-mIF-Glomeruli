package org.mif.serial;

import ij.*;
import ij.gui.GenericDialog;
import ij.io.OpenDialog;
import ij.plugin.PlugIn;
import ij.process.*;
import javax.swing.*;
import javax.swing.filechooser.FileNameExtensionFilter;
import java.io.*;
import java.util.*;

public class OpenSections implements PlugIn {
    @Override public void run(String arg) {
        try{
            if("stack".equals(arg)){
                String path=new OpenDialog("Open an assembled or registered stack",null).getPath();
                if(path!=null)SectionIO.openOutput(path).show();
                return;
            }
            JFileChooser fc=new JFileChooser();fc.setMultiSelectionEnabled(true);
            fc.setFileFilter(new FileNameExtensionFilter("Confocal sections (CZI)","czi"));
            if(fc.showOpenDialog(IJ.getInstance())!=JFileChooser.APPROVE_OPTION)return;
            File[] files=fc.getSelectedFiles();Arrays.sort(files,Comparator.comparing(File::getName));
            StringJoiner names=new StringJoiner("\n");for(File f:files)names.add(f.getAbsolutePath());
            GenericDialog d=new GenericDialog("Physical cut order");
            d.addMessage("One file per physical section. Reorder the lines into cut order before opening.");d.addTextAreas(names.toString(),null,10,75);d.showDialog();
            if(d.wasCanceled())return;
            String[] paths=d.getNextText().trim().split("\\r?\\n");
            ArrayList<ImagePlus> inputs=new ArrayList<>();Set<String> seen=new HashSet<>();
            try{
                for(String path:paths){
                    String id=new File(path.trim()).getCanonicalPath();
                    if(!seen.add(id))throw new IOException("Duplicate section path: "+id);
                    ImagePlus image=SectionIO.read(id);inputs.add(image);
                }
                assemble(inputs).show();
            }catch(Exception e){for(ImagePlus im:inputs)im.close();throw e;}
        }catch(Exception e){IJ.handleException(e);}
    }
    public static ImagePlus assemble(List<ImagePlus> inputs) {
        if(inputs.isEmpty())throw new IllegalArgumentException("Select at least one section.");
        ImagePlus first=inputs.get(0);SectionIO.check(first);int nc=first.getNChannels(),w=first.getWidth(),h=first.getHeight();
        int[] lengths=new int[inputs.size()],ends=new int[lengths.length];
        int pages=0,nz=0;
        for(int s=0;s<lengths.length;s++){
            ImagePlus im=inputs.get(s);SectionIO.check(im);
            if(im.getWidth()!=w || im.getHeight()!=h || im.getNChannels()!=nc)throw new IllegalArgumentException("Section dimensions or channel counts differ.");
            ij.measure.Calibration a=first.getCalibration(),b=im.getCalibration();
            if(!a.getUnit().equals(b.getUnit()) || !near(a.pixelWidth,b.pixelWidth) || !near(a.pixelHeight,b.pixelHeight) || !near(a.pixelDepth,b.pixelDepth))
                throw new IllegalArgumentException("Voxel calibrations differ between sections.");
            lengths[s]=im.getNSlices();nz=Math.addExact(nz,lengths[s]);pages=Math.addExact(pages,im.getStackSize());ends[s]=pages;
        }
        final int count=pages;
        VirtualStack view=new VirtualStack(w,h,null,null){
            public int getSize(){return count;}public int size(){return count;}
            public String getSliceLabel(int index){return null;}
            public ImageProcessor getProcessor(int index){
                int s=Arrays.binarySearch(ends,index);if(s<0)s=-s-1;
                return inputs.get(s).getStack().getProcessor(index-(s==0?0:ends[s-1]));
            }
            public Object getPixels(int i){return getProcessor(i).getPixels();}
        };
        view.setBitDepth(8);ImagePlus result=new ImagePlus("Serial sections",view);result.setDimensions(nc,nz,1);
        result.setOpenAsHyperStack(true);result.setCalibration(first.getCalibration().copy());
        if(nc>1){
            CompositeImage composite=new CompositeImage(result,CompositeImage.COMPOSITE);
            LUT[] luts=first.getLuts();for(int c=1;c<=Math.min(luts.length,nc);c++)composite.setChannelLut(luts[c-1],c);
            result=composite;
        }
        result.setProp(SectionIO.LENGTHS,SectionIO.lengthsText(lengths));result.setProp(SectionIO.STAGE,"assembled");
        IJ.log("Planes per section in cut order: "+SectionIO.lengthsText(lengths));
        return result;
    }
    static boolean near(double a,double b){return Math.abs(a-b)<=1e-6*Math.max(Math.abs(a),Math.abs(b));}
}
