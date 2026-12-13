package org.mif.serial;

import ij.*;
import ij.gui.GenericDialog;
import ij.io.SaveDialog;
import ij.measure.Calibration;
import ij.process.LUT;
import java.awt.Color;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import loci.common.services.ServiceFactory;
import loci.formats.*;
import loci.formats.meta.IMetadata;
import loci.formats.out.OMETiffWriter;
import loci.formats.out.TiffWriter;
import loci.formats.services.OMEXMLService;
import loci.formats.tiff.IFD;
import loci.plugins.BF;
import loci.plugins.in.ImporterOptions;
import ome.units.UNITS;
import ome.units.quantity.Length;

/** Shared image I/O for calibrated 8-bit, single-time-point serial sections. */
public final class SectionIO {
    public static final String LENGTHS="SerialSections.lengths", STAGE="SerialSections.stage";
    private SectionIO() {}
    public static void check(ImagePlus im) {
        if(im==null || im.getBitDepth()!=8 || im.getNFrames()!=1)
            throw new IllegalArgumentException("Select an 8-bit section stack with one time point.");
    }
    public static String lengthsText(int[] lengths) {
        StringJoiner text=new StringJoiner(","); for(int n:lengths)text.add(Integer.toString(n));return text.toString();
    }
    public static int[] lengths(String text,int total) {
        String[] parts=text.trim().split("[,;\\s]+");int[] out=new int[parts.length];long sum=0;
        for(int i=0;i<parts.length;i++){
            try{out[i]=Integer.parseInt(parts[i]);}catch(NumberFormatException e){throw new IllegalArgumentException("Enter each section's plane count in cut order.");}
            if(out[i]<1)throw new IllegalArgumentException("Each section must have at least one plane.");
            sum+=out[i];
        }
        if(sum!=total)throw new IllegalArgumentException("The section lengths sum to "+sum+" but the stack contains "+total+" Z planes.");
        return out;
    }
    public static String defaultLengths(ImagePlus im) {String s=im.getProp(LENGTHS);return s==null?"":s;}
    public static double umFactor(Calibration cal) {
        String unit=cal.getUnit().toLowerCase(Locale.ROOT);
        switch(unit){
            case "um":case "µm":case "μm":case "micron":case "microns":case "micrometer":case "micrometre":return 1;
            case "nm":return .001;case "mm":return 1000;case "cm":return 10000;case "m":return 1e6;
            case "inch":return 25400;case "pixel":case "pixels":case "px":case "":return 0;
            default:throw new IllegalArgumentException("Use calibration in pixels or a supported length unit (nm, µm, mm, cm, m or inch).");
        }
    }
    public static double shiftScale(ImagePlus im) {
        Calibration c=im.getCalibration();double f=umFactor(c);
        if(!Double.isFinite(c.pixelWidth)||c.pixelWidth<=0||!Double.isFinite(c.pixelHeight)||Math.abs(c.pixelHeight-c.pixelWidth)>1e-6*c.pixelWidth)
            throw new IllegalArgumentException("Rigid alignment requires square, positively calibrated XY pixels.");
        return f>0?f*c.pixelWidth:1;
    }
    public static ImagePlus read(String path) throws Exception {
        ImporterOptions o=new ImporterOptions();o.setId(path);o.setVirtual(true);o.setGroupFiles(false);o.setAutoscale(false);
        o.setColorMode(ImporterOptions.COLOR_MODE_COMPOSITE);o.setStackFormat(ImporterOptions.VIEW_HYPERSTACK);o.setStackOrder("XYCZT");o.setQuiet(true);
        ImagePlus[] images=BF.openImagePlus(o);
        if(images.length!=1)throw new IOException("Expected one image series in "+new File(path).getName());
        return images[0];
    }
    public static ImagePlus openOutput(String path)throws Exception{
        ImagePlus im=read(path);
        String p=path.toLowerCase(Locale.ROOT);
        if(p.endsWith(".tif") || p.endsWith(".tiff")){
            try(loci.common.RandomAccessInputStream in=new loci.common.RandomAccessInputStream(path)){
                String xml=new loci.formats.tiff.TiffParser(in).getComment();
                if(xml!=null && xml.contains("<OME") && (xml.contains(LENGTHS+"=") || im.getNFrames()==im.getStackSize())){
                    IMetadata m=new ServiceFactory().getInstance(OMEXMLService.class).createOMEXMLMetadata(normalizedXml(xml));
                    im=restoreFlatOMETiff(im,m);
                    String d=m.getImageDescription(0);
                    if(d!=null)for(String line:d.split("\\r?\\n"))for(String key:new String[]{LENGTHS,STAGE})
                        if(line.startsWith(key+"="))im.setProp(key,line.substring(key.length()+1));
                }
            }
        }
        return im;
    }
    static String normalizedXml(String xml)throws Exception{
        if(!xml.contains("&#"))return xml.trim();
        // Expand character references such as the micrometre symbol before OME unit parsing.
        javax.xml.parsers.DocumentBuilderFactory factory=javax.xml.parsers.DocumentBuilderFactory.newInstance();
        factory.setNamespaceAware(true);factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl",true);
        factory.setFeature("http://xml.org/sax/features/external-general-entities",false);
        factory.setFeature("http://xml.org/sax/features/external-parameter-entities",false);
        org.w3c.dom.Document document=factory.newDocumentBuilder().parse(new org.xml.sax.InputSource(new java.io.StringReader(xml.trim())));
        javax.xml.transform.Transformer serializer=javax.xml.transform.TransformerFactory.newInstance().newTransformer();
        serializer.setOutputProperty(javax.xml.transform.OutputKeys.OMIT_XML_DECLARATION,"yes");
        serializer.setOutputProperty(javax.xml.transform.OutputKeys.ENCODING,"UTF-8");
        java.io.StringWriter output=new java.io.StringWriter();
        serializer.transform(new javax.xml.transform.dom.DOMSource(document),new javax.xml.transform.stream.StreamResult(output));
        return output.toString();
    }
    /** Some older OME-TIFFs open as a flat time series. Recover the declared
     * dimensions only for a complete, contiguous, single-series XYCZT mapping. */
    static ImagePlus restoreFlatOMETiff(ImagePlus input,IMetadata meta) throws Exception {
        if(input.getNFrames()!=input.getStackSize() || input.getStackSize()<2 || meta.getImageCount()!=1) return input;
        if(!"XYCZT".equals(meta.getPixelsDimensionOrder(0).toString())||meta.getPixelsSizeT(0).getValue()!=1 ||
                meta.getPixelsSizeX(0).getValue()!=input.getWidth() || meta.getPixelsSizeY(0).getValue()!=input.getHeight() ||
                meta.getTiffDataCount(0)!=1 || meta.getTiffDataPlaneCount(0,0)==null ||
                meta.getTiffDataPlaneCount(0,0).getValue()!=input.getStackSize())return input;
        ome.xml.model.primitives.NonNegativeInteger[] starts={meta.getTiffDataIFD(0,0),meta.getTiffDataFirstC(0,0),meta.getTiffDataFirstZ(0,0),meta.getTiffDataFirstT(0,0)};
        for(ome.xml.model.primitives.NonNegativeInteger start:starts)if(start!=null&&start.getValue()!=0)return input;
        int nc=meta.getPixelsSizeC(0).getValue(),nz=meta.getPixelsSizeZ(0).getValue();
        if((long)nc*nz!=input.getStackSize())return input;
        input.setDimensions(nc,nz,1);input.setOpenAsHyperStack(true);
        Calibration cal=input.getCalibration().copy();
        Length x=meta.getPixelsPhysicalSizeX(0),y=meta.getPixelsPhysicalSizeY(0),z=meta.getPixelsPhysicalSizeZ(0);
        if(x!=null && y!=null && z!=null){
            cal.setUnit("um");cal.pixelWidth=x.value(UNITS.MICROMETER).doubleValue();
            cal.pixelHeight=y.value(UNITS.MICROMETER).doubleValue();cal.pixelDepth=z.value(UNITS.MICROMETER).doubleValue();
            input.setCalibration(cal);
        }
        if(nc==1)return input;
        CompositeImage result=new CompositeImage(input,CompositeImage.COMPOSITE);
        for(int c=0;c<Math.min(nc,meta.getChannelCount(0));c++){
            ome.xml.model.primitives.Color color=meta.getChannelColor(0,c);
            if(color!=null)result.setChannelLut(LUT.createLutFromColor(new Color(color.getRed(),color.getGreen(),color.getBlue())),c+1);
        }
        result.setPosition(1,1,1);return result;
    }
    public static Path destination(String stem) {
        SaveDialog d=new SaveDialog("Save the new OME-TIFF",stem,".ome.tif");
        if(d.getFileName()==null)return null;
        return Paths.get(d.getDirectory(),d.getFileName()).toAbsolutePath();
    }
    public interface Planes {
        void start(int section,int first,int end)throws Exception;
        byte[] plane(int channel,int z)throws Exception;
    }
    public static byte[] pixels(ImagePlus im,int channel,int z){
        return (byte[])im.getStack().getProcessor(im.getStackIndex(channel,z,1)).getPixels();
    }
    public static void write(ImagePlus im,int w,int h,int[] lengths,String stage,Path target,Planes frames)throws Exception{
        check(im);lengths(lengthsText(lengths),im.getNSlices());
        if(Files.exists(target))throw new IOException("A file already exists at "+target+". Choose a new name.");
        int channels=im.getNChannels(),nz=im.getNSlices();
        IMetadata meta=MetadataTools.createOMEXMLMetadata();
        MetadataTools.populateMetadata(meta,0,stage,true,"XYCZT","uint8",w,h,nz,channels,1,1);
        Calibration cal=im.getCalibration();double unit=umFactor(cal);
        if(unit>0){
            meta.setPixelsPhysicalSizeX(new Length(cal.pixelWidth*unit,UNITS.MICROMETER),0);
            meta.setPixelsPhysicalSizeY(new Length(cal.pixelHeight*unit,UNITS.MICROMETER),0);
            if(cal.pixelDepth>0)meta.setPixelsPhysicalSizeZ(new Length(cal.pixelDepth*unit,UNITS.MICROMETER),0);
        }
        LUT[] luts=im.getLuts();
        for(int c=0;c<channels;c++){
            meta.setChannelName("C"+(c+1),0,c);
            Color col=c<luts.length?new Color(luts[c].getRGB(255)):Color.WHITE;
            meta.setChannelColor(new ome.xml.model.primitives.Color(col.getRed(),col.getGreen(),col.getBlue(),255),0,c);
        }
        meta.setImageDescription(LENGTHS+"="+lengthsText(lengths)+"\n"+STAGE+"="+stage,0);
        Path dir=target.toAbsolutePath().getParent(),tmp=Files.createTempDirectory(dir,".serial-");
        Path staged=tmp.resolve(target.getFileName());
        try{
            IJ.resetEscape();
            try(OMETiffWriter writer=new OMETiffWriter()){
                writer.setMetadataRetrieve(meta);writer.setInterleaved(false);writer.setWriteSequentially(true);
                if((long)w*h*channels*nz>=3800000000L)writer.setBigTiff(true);
                writer.setCompression(TiffWriter.COMPRESSION_ZLIB);writer.setId(staged.toString());
                int first=1;
                for(int s=0;s<lengths.length;s++){
                    int end=first+lengths[s]-1;frames.start(s,first,end);
                    for(int z=first;z<=end;z++){
                        if(IJ.escapePressed())throw new IOException("Cancelled.");
                        for(int c=1;c<=channels;c++){
                            IFD ifd=new IFD();ifd.putIFDValue(IFD.ROWS_PER_STRIP,new long[]{Math.min(h,64)});
                            writer.saveBytes((z-1)*channels+c-1,frames.plane(c,z),ifd,0,0,w,h);
                        }
                        IJ.showProgress(z,nz);
                    }
                    first=end+1;
                }
            }
            Files.move(staged,target);
        }finally{Files.deleteIfExists(staged);Files.deleteIfExists(tmp);IJ.showProgress(1.0);}
    }
}
