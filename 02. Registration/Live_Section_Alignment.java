package org.mif.serial;

import ij.IJ;
import ij.ImagePlus;
import ij.ImageStack;
import ij.WindowManager;
import ij.plugin.ContrastEnhancer;
import ij.plugin.PlugIn;
import ij.plugin.ZProjector;
import java.awt.*;
import java.awt.event.*;
import java.awt.geom.Point2D;
import java.awt.image.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.Locale;
import javax.swing.*;
import javax.swing.filechooser.FileNameExtensionFilter;

/** Interactive Fiji reviewer for adjacent serial sections. Coordinates are native XY pixels. */
public class Live_Section_Alignment implements PlugIn {
    int[] END;
    int sections, width, height, referenceChannel, initialDepth;
    double XY, middleX, middleY;
    String unit, HEADER;
    static String fmt(String f, Object... a) { return String.format(Locale.ROOT, f, a); }
    static String tag(int s) { return fmt("%03d-%03d",s,s+1); }
    public void run(String arg) {
        try {
            ImagePlus im=WindowManager.getCurrentImage();SectionIO.check(im);
            ij.gui.GenericDialog d=new ij.gui.GenericDialog("Review section registration");
            d.addStringField("Planes per section in cut order",SectionIO.defaultLengths(im),45);
            String[] options=new String[im.getNChannels()];
            for(int i=0;i<options.length;i++)options[i]="Channel "+(i+1);
            d.addChoice("Reference channel",options,options[im.getC()-1]);
            d.addNumericField("Initial guide centre (planes inward)",2,0);
            d.showDialog();if(d.wasCanceled())return;
            int[] lengths=SectionIO.lengths(d.getNextString(),im.getNSlices());
            int channel=d.getNextChoiceIndex()+1;
            double guideDepth=d.getNextNumber();
            if(!Double.isFinite(guideDepth)||guideDepth<1||guideDepth!=Math.rint(guideDepth)||guideDepth>Integer.MAX_VALUE)
                throw new IllegalArgumentException("The guide centre must be a positive whole number.");
            Live_Section_Alignment session=new Live_Section_Alignment();
            session.configure(im,lengths,channel,(int)guideDepth);
            SwingUtilities.invokeLater(()->session.new Editor(im).open());
        }catch(Exception e){IJ.handleException(e);}
    }
    void configure(ImagePlus im,int[] lengths,int channel,int depth) {
        if(lengths.length<2)throw new IllegalArgumentException("Provide at least two physical sections.");
        sections=lengths.length;END=new int[sections+1];
        for(int i=0;i<sections;i++)END[i+1]=Math.addExact(END[i],lengths[i]);
        if(END[sections]!=im.getNSlices())throw new IllegalArgumentException("Section lengths do not match the stack.");
        width=im.getWidth();height=im.getHeight();middleX=(width-1)*.5;middleY=(height-1)*.5;
        XY=SectionIO.shiftScale(im);unit=SectionIO.umFactor(im.getCalibration())>0?"µm":"px";
        String columnUnit=unit.equals("µm")?"um":"px";
        HEADER="Join\tClockwise degrees\tX ("+columnUnit+")\tY ("+columnUnit+")\tBasis";
        referenceChannel=channel;initialDepth=depth;
    }
    static Point2D.Double pt(double x,double y) { return new Point2D.Double(x,y); }
    class Join {
        double angle,dx,dy,pivotX=Double.NaN,pivotY=Double.NaN;
        int[] home={1,1},view={1,1};
        boolean exploring=false,single=false,homeSingle=false;
        String basis="unadjusted";
        Point2D.Double[][] points=new Point2D.Double[2][4]; // Confirmed at the working plane.
        SectionTrack[][] tracks=new SectionTrack[2][4];
        Join(){for(int s=0;s<2;s++)for(int k=0;k<4;k++)tracks[s][k]=new SectionTrack();}
        Join copy(){
            Join j=new Join();j.angle=angle;j.dx=dx;j.dy=dy;j.pivotX=pivotX;j.pivotY=pivotY;j.basis=basis;
            j.home=home.clone();j.view=view.clone();j.exploring=exploring;j.single=single;j.homeSingle=homeSingle;
            for(int s=0;s<2;s++)for(int k=0;k<4;k++){
                if(points[s][k]!=null)j.points[s][k]=(Point2D.Double)points[s][k].clone();
                j.tracks[s][k]=tracks[s][k].copy();
            }return j;
        }
        int nFit(){int n=0;for(int k=0;k<3;k++)if(complete(k))n++;return n;}
        boolean complete(int k){return points[0][k]!=null && points[1][k]!=null;}
        Point2D.Double mapped(Point2D.Double p){
            double r=Math.toRadians(angle),c=Math.cos(r),s=Math.sin(r);
            return pt(c*(p.x-middleX)-s*(p.y-middleY)+middleX+dx,s*(p.x-middleX)+c*(p.y-middleY)+middleY+dy);
        }
        Point2D.Double pivot(){return Double.isNaN(pivotX)?pt(middleX+dx,middleY+dy):pt(pivotX,pivotY);}
        void rotateFrom(double old,double x,double y,Point2D.Double pivot,double delta){
            double r=Math.toRadians(delta),c=Math.cos(r),s=Math.sin(r),u=middleX+x-pivot.x,v=middleY+y-pivot.y;
            dx=pivot.x+c*u-s*v-middleX;dy=pivot.y+s*u+c*v-middleY;
            angle=wrap(old+delta);
        }
        boolean fit(){
            int n=nFit();if(n<2)return false;
            double ax=0,ay=0,bx=0,by=0,cross=0,dot=0;
            for(int k=0;k<3;k++)if(complete(k)){
                ax+=points[0][k].x;ay+=points[0][k].y;bx+=points[1][k].x;by+=points[1][k].y;
            }
            ax/=n;ay/=n;bx/=n;by/=n;
            for(int k=0;k<3;k++)if(complete(k)){
                double x=points[1][k].x-bx,y=points[1][k].y-by,u=points[0][k].x-ax,v=points[0][k].y-ay;
                cross+=x*v-y*u;dot+=x*u+y*v;
            }
            if(Math.hypot(dot,cross)<1e-8)return false;
            angle=Math.toDegrees(Math.atan2(cross,dot));dx=0;dy=0;
            Point2D.Double p=mapped(pt(bx,by));dx=ax-p.x;dy=ay-p.y;
            basis=fmt("landmark fit, %d pairs, working planes %d/%d inward",n,home[0],home[1]);return true;
        }
        double error(int k){return points[0][k].distance(mapped(points[1][k]))*XY;}
        double rms(){double a=0;int n=nFit();for(int k=0;k<3;k++)if(complete(k))a+=Math.pow(error(k),2);return Math.sqrt(a/n);}
        String encodePoints(){
            StringBuilder b=new StringBuilder();for(int k=0;k<4;k++)for(int side=0;side<2;side++){
                if(b.length()>0)b.append(';');Point2D.Double p=points[side][k];b.append(p==null?"-":fmt("%.6f,%.6f",p.x,p.y));
            }return b.toString();
        }
        void decodePoints(String data){
            String[] ps=data.split(";",-1);if(ps.length!=8)throw new IllegalArgumentException("Expected eight landmark positions.");
            for(int i=0;i<8;i++)if(!ps[i].equals("-")){
                String[] xy=ps[i].split(",");Point2D.Double p=nativePoint(xy[0],xy[1]);
                points[i%2][i/2]=p;tracks[i%2][i/2].put(home[i%2],p);
            }
        }
        String encodeTracks(){
            StringBuilder b=new StringBuilder();for(int side=0;side<2;side++)for(int k=0;k<4;k++)
                for(java.util.Map.Entry<Integer,Point2D.Double> m:tracks[side][k].marks.entrySet()){
                    if(b.length()>0)b.append(';');
                    b.append(fmt("%d,%d,%d,%.6f,%.6f",side,k,m.getKey(),m.getValue().x,m.getValue().y));
                }
            return b.toString();
        }
        void decodeTracks(String fields,int join){
            if(fields.isEmpty())return;
            for(String token:fields.split(";")){
                String[] p=token.split(",");if(p.length!=5)throw new IllegalArgumentException("Invalid landmark track.");
                int side=Integer.parseInt(p[0]),k=Integer.parseInt(p[1]);if(side<0||side>1||k<0||k>3)throw new IllegalArgumentException("Invalid landmark number.");
                tracks[side][k].put(plane(p[2],join+side),nativePoint(p[3],p[4]));
            }
        }
        String signature(){
            return fmt("%.10f;%.10f;%.10f;%s;%s;%d;%d;%s|%s|%s",angle,dx,dy,Double.toString(pivotX),Double.toString(pivotY),home[0],home[1],basis,encodePoints(),encodeTracks());
        }
    }
    static double wrap(double angle){return angle-360*Math.floor((angle+180)/360);}
    Point2D.Double nativePoint(String a,String b){
        double x=number(a),y=number(b);if(x<0||x>width-1||y<0||y>height-1)throw new IllegalArgumentException("Point outside the field.");return pt(x,y);
    }
    static double number(String text) {
        double v=Double.parseDouble(text.trim());
        if(!Double.isFinite(v))throw new IllegalArgumentException("A placement is not finite."); return v;
    }
    static int limit(int n,int lo,int hi) {return Math.max(lo,Math.min(hi,n));}
    int maxDepth(int section) {return Math.max(1,sectionLength(section)-2);}
    Join defaultJoin(int s) {
        Join j=new Join();j.home=new int[]{Math.min(initialDepth,sectionLength(s)),Math.min(initialDepth,sectionLength(s+1))};j.view=j.home.clone();return j;
    }
    Join[] initial() {
        Join[] js=new Join[sections];for(int i=1;i<sections;i++)js[i]=defaultJoin(i);
        return js;
    }
    Join[] copy(Join[] js) {Join[] out=new Join[sections];for(int i=1;i<sections;i++)out[i]=js[i].copy();return out;}
    int sectionLength(int section){return END[section]-END[section-1];}
    int plane(String value,int section){
        int n=Integer.parseInt(value);if(n<1||n>sectionLength(section))throw new IllegalArgumentException("Depth outside section "+section);return n;
    }
    int oldDepth(int center,int section){return limit(center-1,1,maxDepth(section));}
    String table(Join[] js){
        StringBuilder b=new StringBuilder(HEADER+"\tEarlier depth\tLater depth\tLandmark earlier depth\tLandmark later depth\tLandmarks (native x,y)"
            +"\tFormat\tWorking plane A\tWorking plane B\tViewed plane A\tViewed plane B\tExploring\tSingle plane\tWorking single\tPivot x\tPivot y\tManual depth marks\n");
        for(int s=1;s<sections;s++){
            Join j=js[s];b.append(fmt("%s\t%.8f\t%.8f\t%.8f\t%s\t%d\t%d\t%d\t%d\t%s\tv2\t%d\t%d\t%d\t%d\t%b\t%b\t%b\t%s\t%s\t%s%n",
                tag(s),j.angle,j.dx*XY,j.dy*XY,j.basis,oldDepth(j.view[0],s),oldDepth(j.view[1],s+1),oldDepth(j.home[0],s),oldDepth(j.home[1],s+1),
                j.encodePoints(),j.home[0],j.home[1],j.view[0],j.view[1],j.exploring,j.single,j.homeSingle,
                Double.isNaN(j.pivotX)?"-":fmt("%.6f",j.pivotX),Double.isNaN(j.pivotY)?"-":fmt("%.6f",j.pivotY),j.encodeTracks()));
        }return b.toString();
    }
    Join[] parse(String log){
        String[] lines=log==null?new String[0]:log.replace("\r","").replace("\uFEFF","").split("\n");
        for(int h=lines.length-1;h>=0;h--){
            if(!lines[h].startsWith(HEADER)||h+sections-1>=lines.length)continue;
            Join[] js=new Join[sections];boolean complete=true;
            for(int s=1;s<sections;s++){
                String[] row=lines[h+s].split("\t",-1);
                if(row.length<5||!row[0].equals(tag(s))){complete=false;break;}
                Join j=defaultJoin(s);js[s]=j;j.angle=number(row[1]);j.dx=number(row[2])/XY;j.dy=number(row[3])/XY;
                if(Math.abs(j.angle)>360||Math.abs(j.dx)>2d*width||Math.abs(j.dy)>2d*height)throw new IllegalArgumentException("Placement exceeds this field.");
                j.basis=row[4].trim();
                if(row.length>10){
                    if(row.length<21||!row[10].equals("v2"))throw new IllegalArgumentException("Unrecognized extended placements table.");
                    j.home=new int[]{plane(row[11],s),plane(row[12],s+1)};j.view=new int[]{plane(row[13],s),plane(row[14],s+1)};
                    j.exploring=Boolean.parseBoolean(row[15]);j.single=Boolean.parseBoolean(row[16]);j.homeSingle=Boolean.parseBoolean(row[17]);
                    if(!row[18].equals("-")||!row[19].equals("-")){Point2D.Double p=nativePoint(row[18],row[19]);j.pivotX=p.x;j.pivotY=p.y;}
                    j.decodePoints(row[9]);j.decodeTracks(row[20],s);
                }else if(row.length==10){
                    j.home=new int[]{depth(row[7],s)+1,depth(row[8],s+1)+1};j.view=new int[]{depth(row[5],s)+1,depth(row[6],s+1)+1};
                    j.exploring=j.home[0]!=j.view[0]||j.home[1]!=j.view[1];j.decodePoints(row[9]);
                }
            }
            if(complete)return js;
        }
        throw new IllegalArgumentException("No complete table for these sections was found. Open your placements TSV or load the Fiji Log from the run you want.");
    }
    int depth(String text,int section) {
        int d=Integer.parseInt(text);if(d<1 || d>maxDepth(section))throw new IllegalArgumentException("Depth outside section "+section);return d;
    }
    class Guide {
        final byte[] intensity;
        final BufferedImage gray;
        Guide(byte[] samples) {
            intensity=samples;gray=new BufferedImage(width,height,BufferedImage.TYPE_INT_RGB);
            int[] rgb=((DataBufferInt)gray.getRaster().getDataBuffer()).getData();
            for(int i=0;i<rgb.length;i++)rgb[i]=(samples[i]&255)*0x10101;
        }
    }
    Guide guide(ImagePlus im,int z,int count) {
        ImageStack st=new ImageStack(width,height);
        for(int k=0;k<count;k++)st.addSlice(null,im.getStack().getProcessor(im.getStackIndex(referenceChannel,z+k,1)));
        ImagePlus mean=count==1?new ImagePlus("single plane",st.getProcessor(1).duplicate()):ZProjector.run(new ImagePlus("guide",st),"avg",1,count);
        ContrastEnhancer ce=new ContrastEnhancer();ce.setNormalize(true);ce.stretchHistogram(mean,.35);
        return new Guide((byte[])mean.getProcessor().getPixels());
    }
    int value(byte[] src,double x,double y) {
        if(x<0 || y<0 || x>width-1 || y>height-1)return 0;
        int i=(int)x,j=(int)y,ii=Math.min(i+1,width-1),jj=Math.min(j+1,height-1);
        double a=x-i,b=y-j; j*=width; jj*=width;
        return (int)(.5+(1-b)*((1-a)*(src[j+i]&255)+a*(src[j+ii]&255))+b*((1-a)*(src[jj+i]&255)+a*(src[jj+ii]&255)));
    }
    void blend(BufferedImage image,Guide fixed,Guide moving,Join j,boolean before) {
        int size=image.getWidth();int[] rgb=((DataBufferInt)image.getRaster().getDataBuffer()).getData();
        double r=before?0:Math.toRadians(j.angle),c=Math.cos(r),s=Math.sin(r);
        double dx=before?0:j.dx,dy=before?0:j.dy, step=(double)width/size, x0=step*.5-.5;
        for(int v=0;v<image.getHeight();v++){
            double y=(v+.5)*step-.5;
            double tx=c*(x0-middleX-dx)+s*(y-middleY-dy)+middleX,ty=-s*(x0-middleX-dx)+c*(y-middleY-dy)+middleY;
            for(int u=0;u<size;u++,tx+=c*step,ty-=s*step){
                int mag=value(fixed.intensity,x0+u*step,y),green=value(moving.intensity,tx,ty);
                rgb[v*size+u]=mag*0x10001+(green<<8);
            }
        }
    }
    class Editor {
        final ImagePlus im;
        Join[] joins,baseline;
        int index=1,selectedSide=-1,selectedSlot=-1;
        boolean loading=false,pivotMode=false;
        Join pending;
        String pendingName;
        class Edit {
            final Join state;final String name;
            Edit(Join state,String name){this.state=state;this.name=name;}
        }
        class History {
            final java.util.Deque<Edit> undo=new java.util.ArrayDeque<>(),redo=new java.util.ArrayDeque<>();
        }
        final History[] histories=new History[sections];
        final Guide[] guides=new Guide[2];
        final String[] guideKey={"",""};
        JFrame frame;
        final JComboBox<String> choose=new JComboBox<>(),slot=new JComboBox<>(new String[]{"Auto","1","2","3","4 (check)"});
        final JSlider[] depths={new JSlider(),new JSlider()};
        final JLabel[] titles={new JLabel(),new JLabel(),new JLabel("Live overlay    Magenta = earlier  ·  Green = later",SwingConstants.CENTER)};
        final JLabel[] range={new JLabel(),new JLabel()};
        final JSpinner angle=new JSpinner(new SpinnerNumberModel(0.,-180.,180.,.1));
        final Canvas[] canvases=new Canvas[3];
        final JCheckBox before=new JCheckBox("Show unadjusted"),markers=new JCheckBox("Show points",true),single=new JCheckBox("Single optical plane");
        final JToggleButton explore=new JToggleButton("Explore depth"),pivotButton=new JToggleButton("Set pivot");
        final JButton undo=new JButton("Undo"),redo=new JButton("Redo"),confirmPoint=new JButton("Confirm point here"),deletePoint=new JButton("Delete point");
        final JLabel score=new JLabel(),message=new JLabel(),location=new JLabel();
        final java.util.LinkedHashMap<String,Guide> guideCache=new java.util.LinkedHashMap<String,Guide>(12,.75f,true){
            protected boolean removeEldestEntry(java.util.Map.Entry<String,Guide> entry){return size()>8;}
        };
        Editor(ImagePlus im){
            this.im=im;
            joins=initial();
            baseline=copy(joins);for(int s=1;s<sections;s++)histories[s]=new History();
        }
        Join j(){return joins[index];}
        void open(){
            frame=new JFrame("Live Section Alignment 3");
            frame.setDefaultCloseOperation(JFrame.DO_NOTHING_ON_CLOSE);
            frame.addWindowListener(new WindowAdapter(){public void windowClosing(WindowEvent e){
                if(!dirty()||ask("Close without saving your latest placement or landmark edits?"))frame.dispose();
            }});
            frame.setJMenuBar(menu());frame.setContentPane(panel());
            Rectangle bounds=GraphicsEnvironment.getLocalGraphicsEnvironment().getMaximumWindowBounds();
            frame.setSize(Math.min(1400,bounds.width),Math.min(800,bounds.height));frame.setLocationRelativeTo(null);frame.setVisible(true);
        }
        JMenuBar menu(){
            JMenuBar bar=new JMenuBar();JMenu file=new JMenu("File"),points=new JMenu("Landmarks"),placement=new JMenu("Placement"),help=new JMenu("Help");
            for(JMenu m:new JMenu[]{file,points,placement,help})bar.add(m);
            item(file,"Open placements TSV...",()->load(0));item(file,"Load last Fiji Log table",()->load(1));
            item(file,"Save placements TSV...",this::save);
            item(points,"Confirm selected point here",this::confirmSelected);item(points,"Delete selected point",()->remove(false));item(points,"Delete both points of selected pair",()->remove(true));
            item(points,"Go to last tracked plane",this::lastSeen);
            item(points,"Clear all points in this join",this::clearPoints);
            item(placement,"Revert join to last saved or opened placement",this::revert);
            item(placement,"Leave this join unadjusted",this::zero);item(placement,"Reset pivot to moving image centre",this::resetPivot);
            item(help,"Controls",()->info("Overlay: drag or Shift-drag to translate. Ctrl-drag to rotate. Set pivot, then click a position in the overlay.\n"
                +"Raw images: click to place, drag a point to move it, right-click for point or pair deletion. Pair 4 is held out.\n"
                +"Explore depth: scroll over either section to browse it. Click a feature to mark its depth; add another mark if its trace becomes uncertain.\n"
                +"Return to working planes: dashed points show predicted positions. A ? marks where tracking stopped. Confirm a visible match or drag it to the feature.\n"
                +"Ctrl+Z undoes one edit; Ctrl+Y or Ctrl+Shift+Z redoes it. Each join has its own history."));
            return bar;
        }
        JPanel panel(){
            JPanel root=new JPanel(new BorderLayout(3,3)),top=new JPanel();top.setLayout(new BoxLayout(top,BoxLayout.Y_AXIS));
            JPanel line=row();
            for(int s=1;s<sections;s++)choose.addItem(tag(s));choose.setSelectedIndex(index-1);line.add(new JLabel("Join"));line.add(choose);
            button(line,"Open TSV...",()->load(0));button(line,"Save TSV...",this::save);
            line.add(undo);line.add(redo);
            line.add(explore);line.add(single);top.add(line);root.add(top,BorderLayout.NORTH);
            JPanel views=new JPanel(new GridLayout(1,3,5,0));
            for(int n=0;n<3;n++){
                JPanel col=new JPanel(new BorderLayout());titles[n].setHorizontalAlignment(SwingConstants.CENTER);
                col.add(titles[n],BorderLayout.NORTH);canvases[n]=new Canvas(this,n);col.add(canvases[n]);
                JPanel controls=new JPanel(new BorderLayout());
                if(n<2){final int side=n;depths[n].setMinimum(1);depths[n].setToolTipText("Inward optical plane. Moving the slider pauses alignment for depth exploration.");
                    controls.add(depths[n]);range[n].setHorizontalAlignment(SwingConstants.CENTER);controls.add(range[n],BorderLayout.SOUTH);
                    depths[n].addChangeListener(ev->{if(!loading)view(side,depths[side].getValue());});
                }else{JPanel options=row();options.add(before);options.add(markers);controls.add(options);}
                col.add(controls,BorderLayout.SOUTH);views.add(col);
            }root.add(views);
            JPanel bottom=new JPanel();bottom.setLayout(new BoxLayout(bottom,BoxLayout.Y_AXIS));
            line=row();line.add(new JLabel("Rotation (°)"));line.add(angle);line.add(pivotButton);
            line.add(new JLabel("Point pair"));line.add(slot);line.add(confirmPoint);line.add(deletePoint);bottom.add(line);
            for(JLabel lab:new JLabel[]{score,location,message}){JPanel p=row();p.add(lab);bottom.add(p);}root.add(bottom,BorderLayout.SOUTH);
            choose.addActionListener(ev->{if(!loading)switchTo(choose.getSelectedIndex()+1);});
            explore.addActionListener(ev->toggleExplore());single.addActionListener(ev->{if(!loading){j().single=single.isSelected();if(!j().exploring)j().homeSingle=j().single;refresh(true);}});
            pivotButton.addActionListener(ev->{pivotMode=pivotButton.isSelected();refresh(false);});
            angle.addChangeListener(ev->{if(!loading&&!j().exploring){double target=((Number)angle.getValue()).doubleValue();change("Rotate",()->rotate(target-j().angle));}});
            before.addActionListener(ev->refresh(false));markers.addActionListener(ev->refresh(false));
            undo.addActionListener(ev->undo(false));redo.addActionListener(ev->undo(true));confirmPoint.addActionListener(ev->confirmSelected());deletePoint.addActionListener(ev->remove(false));
            bind(root,"control Z",()->undo(false));bind(root,"control Y",()->undo(true));bind(root,"control shift Z",()->undo(true));
            bind(root,"meta Z",()->undo(false));bind(root,"meta shift Z",()->undo(true));bind(root,"DELETE",()->remove(false));bind(root,"control S",this::save);
            refresh(true);return root;
        }
        void bind(JComponent p,String key,Runnable action){
            p.getInputMap(JComponent.WHEN_IN_FOCUSED_WINDOW).put(KeyStroke.getKeyStroke(key),key);
            p.getActionMap().put(key,new AbstractAction(){public void actionPerformed(ActionEvent ev){action.run();}});
        }
        JPanel row(){return new JPanel(new FlowLayout(FlowLayout.LEFT,6,2));}
        void button(JPanel p,String name,Runnable action){JButton b=new JButton(name);b.addActionListener(e->action.run());p.add(b);}
        void item(JMenu m,String name,Runnable action){JMenuItem it=new JMenuItem(name);it.addActionListener(e->action.run());m.add(it);}
        boolean ask(String s){return JOptionPane.showConfirmDialog(frame,s,"Live Section Alignment",JOptionPane.YES_NO_OPTION)==JOptionPane.YES_OPTION;}
        void info(String s){JOptionPane.showMessageDialog(frame,s,"Live Section Alignment",JOptionPane.INFORMATION_MESSAGE);}
        void begin(String name){if(pending!=null)finish();pending=j().copy();pendingName=name;}
        void finish(){
            if(pending==null)return;
            if(!pending.signature().equals(j().signature())){
                History h=histories[index];h.undo.addLast(new Edit(pending,pendingName));if(h.undo.size()>100)h.undo.removeFirst();h.redo.clear();
            }
            pending=null;historyButtons();
        }
        void change(String name,Runnable action){begin(name);action.run();finish();refresh(false);}
        void historyButtons(){
            History h=histories[index];undo.setEnabled(!h.undo.isEmpty());redo.setEnabled(!h.redo.isEmpty());
            undo.setToolTipText(h.undo.isEmpty()?"Nothing to undo in this join":"Undo "+h.undo.peekLast().name+" (Ctrl+Z)");
            redo.setToolTipText(h.redo.isEmpty()?"Nothing to redo in this join":"Redo "+h.redo.peekLast().name+" (Ctrl+Y)");
        }
        boolean dirty(){for(int s=1;s<sections;s++)if(!joins[s].signature().equals(baseline[s].signature()))return true;return false;}
        void undo(boolean forward){
            finish();History h=histories[index];java.util.Deque<Edit> from=forward?h.redo:h.undo,to=forward?h.undo:h.redo;
            if(from.isEmpty())return;Edit edit=from.removeLast();to.addLast(new Edit(j().copy(),edit.name));joins[index]=edit.state;
            pivotMode=false;before.setSelected(false);refresh(true);message.setText((forward?"Redid ":"Undid ")+edit.name+".");
        }
        void switchTo(int s){
            finish();index=s;selectedSide=selectedSlot=-1;slot.setSelectedIndex(0);before.setSelected(false);pivotMode=false;refresh(true);
        }
        void toggleExplore(){
            finish();Join q=j();if(q.exploring){q.exploring=false;q.view=q.home.clone();q.single=q.homeSingle;}
            else{q.homeSingle=q.single;q.exploring=true;q.single=true;}
            pivotMode=false;refresh(true);
        }
        void view(int side,int inward){
            Join q=j();int z=limit(inward,1,sectionLength(index+side));if(q.view[side]==z)return;
            if(!q.exploring){q.exploring=true;q.homeSingle=q.single;q.single=true;pivotMode=false;}
            q.view[side]=z;refresh(true);
        }
        void wheel(int side,int n){
            if(side<2)view(side,j().view[side]+n);
            else{view(0,j().view[0]+n);view(1,j().view[1]+n);}
        }
        void rotate(double delta){
            Join q=j();q.rotateFrom(q.angle,q.dx,q.dy,q.pivot(),delta);manual();
        }
        void manual(){j().basis="manually adjusted";before.setSelected(false);}
        void setPivot(Point2D.Double p){change("Set pivot",()->{j().pivotX=p.x;j().pivotY=p.y;pivotMode=false;});}
        void resetPivot(){change("Reset pivot",()->{j().pivotX=j().pivotY=Double.NaN;pivotMode=false;});}
        void zero(){if(j().exploring)return;change("Leave unadjusted",()->{j().dx=j().dy=j().angle=0;j().basis="unadjusted";before.setSelected(false);});}
        void revert(){change("Revert join",()->{joins[index]=baseline[index].copy();before.setSelected(false);});refresh(true);}
        SectionTrack.Estimate estimate(int side,int k){return j().tracks[side][k].at(im,END,referenceChannel,index,side,j().view[side]);}
        int nearest(int side,Point2D.Double p,double radius){
            int best=-1;for(int k=0;k<4;k++){
                SectionTrack.Estimate a=estimate(side,k);if(a==null)continue;double d=p.distance(a.xy);
                if(d<radius){radius=d;best=k;}
            }return best;
        }
        int chooseSlot(int side){
            if(slot.getSelectedIndex()>0)return slot.getSelectedIndex()-1;
            for(int k=0;k<4;k++)if(j().tracks[side][k].empty()&&!j().tracks[1-side][k].empty())return k;
            for(int k=0;k<4;k++)if(j().tracks[side][k].empty())return k;
            return -1;
        }
        void refitOrKeep(){
            if(!j().fit())j().basis="current placement retained; insufficient independent fit points";
            before.setSelected(false);
        }
        void put(int side,int k,Point2D.Double p){
            Join q=j();q.tracks[side][k].put(q.view[side],p);selectedSide=side;selectedSlot=k;
            if(!q.exploring){
                q.points[side][k]=(Point2D.Double)p.clone();
                if(k<3&&q.complete(k))refitOrKeep();
            }else if(q.view[side]==q.home[side]&&q.points[side][k]!=null){
                q.points[side][k]=null;
                q.basis="placement retained while exploring";
            }
            markers.setSelected(true);refresh(false);
        }
        void select(int side,int k){selectedSide=side;selectedSlot=k;refresh(false);}
        void confirmSelected(){
            if(selectedSide<0||selectedSlot<0||j().exploring)return;
            SectionTrack.Estimate a=estimate(selectedSide,selectedSlot);
            if(a==null||a.reached!=j().home[selectedSide]){message.setText("Tracking stopped early. Click or drag the point onto a visible feature at the working plane.");return;}
            change("Confirm landmark",()->put(selectedSide,selectedSlot,a.xy));
        }
        void lastSeen(){
            if(selectedSide<0||selectedSlot<0)return;
            SectionTrack.Estimate a=estimate(selectedSide,selectedSlot);
            if(a!=null)view(selectedSide,a.reached);
        }
        void remove(boolean pair){
            if(selectedSide<0||selectedSlot<0)return;final int k=selectedSlot;
            change(pair?"Delete landmark pair":"Delete landmark point",()->{
                boolean hadFit=k<3&&j().complete(k);
                for(int s=0;s<2;s++)if(pair||s==selectedSide){j().tracks[s][k].clear();j().points[s][k]=null;}
                if(hadFit&&!j().exploring)refitOrKeep();
                else if(hadFit)j().basis="placement retained while exploring after landmark deletion";
            });
        }
        void clearPoints(){change("Clear landmarks",()->{
            for(int s=0;s<2;s++)for(int k=0;k<4;k++){j().tracks[s][k].clear();j().points[s][k]=null;}
            if(!j().basis.startsWith("unadjusted"))j().basis="current placement retained after clearing landmarks";
        });}
        void guides(){
            Join q=j();for(int side=0;side<2;side++){
                int centre=q.view[side],max=sectionLength(index+side);
                int lo=q.single?centre:Math.max(1,centre-1),hi=q.single?centre:Math.min(max,centre+1);
                int z1=SectionTrack.global(END,index,side,lo),z2=SectionTrack.global(END,index,side,hi);
                int z=Math.min(z1,z2),num=hi-lo+1;String key=z+"/"+num;
                if(!guideKey[side].equals(key)){
                    Guide g=guideCache.get(key);if(g==null){g=guide(im,z,num);guideCache.put(key,g);}
                    guides[side]=g;guideKey[side]=key;
                }
                titles[side].setText(fmt("%s %03d   ·   Z %s",side==0?"Fixed":"Moving",index+side,num==1?""+z:z+"–"+(z+num-1)));
                range[side].setText(fmt("Inward plane %d of %d   ·   Working plane %d",centre,max,q.home[side]));
                depths[side].setMaximum(max);depths[side].setValue(centre);
            }
        }
        void refresh(boolean images){
            Join q=j();loading=true;
            try{
                if(images)guides();historyButtons();explore.setSelected(q.exploring);explore.setText(q.exploring?"Return to working planes":"Explore depth");
                single.setSelected(q.single);angle.setValue(wrap(q.angle));angle.setEnabled(!q.exploring);
                pivotButton.setEnabled(!q.exploring);pivotButton.setSelected(pivotMode);
                boolean picked=selectedSlot>=0&&selectedSide>=0;SectionTrack.Estimate e=picked?estimate(selectedSide,selectedSlot):null;
                boolean canConfirm=e!=null&&!q.exploring&&e.reached==q.home[selectedSide]&&q.points[selectedSide][selectedSlot]==null;
                confirmPoint.setEnabled(canConfirm);deletePoint.setEnabled(e!=null);
                String metrics=q.nFit()==0?"":fmt("   ·   %d fitted, RMS %.1f "+unit,q.nFit(),q.rms());
                if(q.complete(3))metrics+=fmt("   ·   Check 4: %.1f "+unit,q.error(3));
                score.setText(fmt("%s    X %+.2f "+unit+"    Y %+.2f "+unit+"    Angle %+.2f°   ·   %s%s",tag(index),q.dx*XY,q.dy*XY,q.angle,q.basis,metrics));
                if(e==null)location.setText("Pairs 1–3 fit the placement. Pair 4 is held out for checking.");
                else{String kind=e.manual?"marked here":(e.reached==q.view[selectedSide]?"followed to this plane":"tracking stopped at inward plane "+e.reached+" (?)");
                    boolean confirmed=!q.exploring&&q.points[selectedSide][selectedSlot]!=null;
                    location.setText(fmt("Pair %d%s   ·   %s section   ·   %s%s",selectedSlot+1,selectedSlot==3?" (check)":"",selectedSide==0?"earlier":"later",kind,confirmed?"   ·   confirmed at working plane":""));
                }
                message.setText(q.exploring?"Alignment paused. Scroll either image and mark the feature. Return to working planes to check its trace.":
                    pivotMode?"Click the centre of rotation in the overlay.":(before.isSelected()?"Viewing the unadjusted overlay. Untick Show unadjusted to move the green image.":
                    "Overlay: drag to move, Ctrl-drag to rotate. Raw views: click to place, drag to move a point, right-click to delete."));
            }finally{loading=false;}
            for(Canvas c:canvases)if(c!=null)c.repaint();
        }
        void load(int source){
            try{
                String data;
                if(source==0){JFileChooser f=new JFileChooser();f.setFileFilter(new FileNameExtensionFilter("Placements TSV or text","tsv","txt"));if(f.showOpenDialog(frame)!=JFileChooser.APPROVE_OPTION)return;data=new String(Files.readAllBytes(f.getSelectedFile().toPath()),StandardCharsets.UTF_8);}
                else data=IJ.getLog();
                Join[] next=parse(data);
                if(dirty()&&!ask("Replace these unsaved edits with the selected placements?"))return;
                joins=next;baseline=copy(next);pending=null;for(int i=1;i<sections;i++)histories[i]=new History();switchTo(index);
            }catch(Exception e){info(e.getMessage());}
        }
        void save(){
            JFileChooser f=new JFileChooser();f.setFileFilter(new FileNameExtensionFilter("Placements TSV","tsv"));f.setSelectedFile(new File("serial_section_placements.tsv"));
            if(f.showSaveDialog(frame)!=JFileChooser.APPROVE_OPTION)return;File file=f.getSelectedFile();
            if(!file.getName().toLowerCase(Locale.ROOT).endsWith(".tsv"))file=new File(file.getPath()+".tsv");
            if(file.exists()&&!ask("Replace "+file.getName()+"?"))return;
            try{writeTSV(file.toPath(),table(joins));baseline=copy(joins);message.setText("Saved placements and depth marks to "+file.getName()+".");}
            catch(IOException ex){info(ex.getMessage());}
        }
        void writeTSV(Path target,String content)throws IOException{
            Path tmp=Files.createTempFile(target.toAbsolutePath().getParent(),".placements-",".tmp");
            try{Files.write(tmp,content.getBytes(StandardCharsets.UTF_8));
                try{Files.move(tmp,target,StandardCopyOption.ATOMIC_MOVE,StandardCopyOption.REPLACE_EXISTING);}
                catch(AtomicMoveNotSupportedException e){Files.move(tmp,target,StandardCopyOption.REPLACE_EXISTING);}
            }finally{Files.deleteIfExists(tmp);}
        }
    }
    class Canvas extends JPanel {
        final Editor e;final int side;
        Point2D.Double grabbed,centre;
        int handle=-1;
        boolean turning=false,held=false;
        double startX,startY,startAngle;
        BufferedImage fused;
        Canvas(Editor editor,int side){
            e=editor;this.side=side;setBackground(Color.BLACK);setMinimumSize(new Dimension(95,95));
            setToolTipText(side==2?"Drag to translate. Ctrl-drag to rotate. Scroll to explore both depths.":"Scroll to browse depth. Drag a landmark or right-click it for editing.");
            MouseAdapter events=new MouseAdapter(){
                public void mousePressed(MouseEvent ev){
                    Point2D.Double p=position(ev,false);if(p==null)return;
                    if(SwingUtilities.isRightMouseButton(ev)){
                        if(side<2){int k=e.nearest(side,p,radius());if(k>=0){e.select(side,k);popup(ev,k,p);}}return;
                    }
                    if(!SwingUtilities.isLeftMouseButton(ev))return;
                    if(side==2){
                        if(e.j().exploring||e.before.isSelected())return;
                        if(e.pivotMode||ev.isAltDown()){e.setPivot(p);return;}
                        startX=e.j().dx;startY=e.j().dy;startAngle=e.j().angle;centre=e.j().pivot();
                        turning=ev.isControlDown()||ev.isMetaDown();
                        if(turning&&centre.distance(p)<5)return;
                        e.begin(turning?"Rotate":"Translate");
                    }else{
                        int k=e.nearest(side,p,radius());
                        if(k<0){
                            k=e.chooseSlot(side);
                            if(k<0){e.message.setText("Four points are in use. Select a pair number to relocate it, or delete an existing point.");return;}
                            e.begin("Place landmark");e.put(side,k,p);
                        }else{e.begin("Move landmark");e.select(side,k);}
                        handle=k;
                    }
                    grabbed=p;held=true;
                }
                public void mouseDragged(MouseEvent ev){
                    if(!held||(ev.getModifiersEx()&MouseEvent.BUTTON1_DOWN_MASK)==0)return;
                    Point2D.Double p=position(ev,true);
                    if(side<2){e.put(side,handle,pt(Math.max(0,Math.min(width-1,p.x)),Math.max(0,Math.min(height-1,p.y))));return;}
                    if(turning){
                        if(centre.distance(p)<2)return;
                        double theta=Math.atan2(p.y-centre.y,p.x-centre.x)-Math.atan2(grabbed.y-centre.y,grabbed.x-centre.x);
                        e.j().rotateFrom(startAngle,startX,startY,centre,Math.toDegrees(theta));
                    }else{e.j().dx=startX+p.x-grabbed.x;e.j().dy=startY+p.y-grabbed.y;}
                    e.manual();e.refresh(false);
                }
                public void mouseReleased(MouseEvent ev){
                    if(held){e.finish();held=false;e.refresh(false);}grabbed=null;handle=-1;turning=false;
                }
                public void mouseWheelMoved(MouseWheelEvent ev){if(!held)e.wheel(side,ev.getWheelRotation());}
            };
            addMouseListener(events);addMouseMotionListener(events);addMouseWheelListener(events);
        }
        double radius(){return Math.max(4,10./Math.max(1e-9,zoom()));}
        void popup(MouseEvent ev,int k,Point2D.Double p){
            JPopupMenu menu=new JPopupMenu();
            JMenuItem anchor=new JMenuItem(e.j().exploring?"Mark feature here at this depth":"Confirm this location at working plane");
            anchor.addActionListener(a->e.change("Mark at current plane",()->e.put(side,k,p)));menu.add(anchor);
            SectionTrack.Estimate current=e.estimate(side,k);
            if(current!=null&&current.reached!=e.j().view[side]){
                JMenuItem jump=new JMenuItem("Go to last tracked plane ("+current.reached+")");
                jump.addActionListener(a->e.lastSeen());menu.add(jump);
            }
            JMenuItem remove=new JMenuItem("Delete this point");remove.addActionListener(a->e.remove(false));menu.add(remove);
            JMenuItem both=new JMenuItem("Delete both points of pair "+(k+1));both.addActionListener(a->e.remove(true));menu.add(both);
            menu.show(this,ev.getX(),ev.getY());
        }
        double zoom(){return Math.min((double)getWidth()/width,(double)getHeight()/height);}
        int drawWidth(){return Math.max(1,(int)Math.round(width*zoom()));}
        int drawHeight(){return Math.max(1,(int)Math.round(height*zoom()));}
        Point2D.Double position(MouseEvent ev,boolean outside){
            int w=drawWidth(),h=drawHeight();
            double x=(ev.getX()-(getWidth()-w)/2+.5)*width/w-.5,y=(ev.getY()-(getHeight()-h)/2+.5)*height/h-.5;
            if(!outside&&(x<-.5||y<-.5||x>width-.5||y>height-.5))return null;
            return outside?pt(x,y):pt(Math.max(0,Math.min(width-1,x)),Math.max(0,Math.min(height-1,y)));
        }
        int disp(double n,int w){return (int)Math.round((n+.5)*w/width-.5);}
        protected void paintComponent(Graphics g){
            super.paintComponent(g);int w=drawWidth(),h=drawHeight();if(e.guides[1]==null)return;
            Graphics2D p=(Graphics2D)g.create();p.translate((getWidth()-w)/2,(getHeight()-h)/2);
            p.setRenderingHint(RenderingHints.KEY_INTERPOLATION,RenderingHints.VALUE_INTERPOLATION_BILINEAR);
            if(side<2)p.drawImage(e.guides[side].gray,0,0,w,h,null);
            else{
                int nx=Math.min(w,width),ny=Math.max(1,(int)Math.round((double)nx*height/width));
                if(fused==null||fused.getWidth()!=nx||fused.getHeight()!=ny)fused=new BufferedImage(nx,ny,BufferedImage.TYPE_INT_RGB);
                blend(fused,e.guides[0],e.guides[1],e.j(),e.before.isSelected());p.drawImage(fused,0,0,w,h,null);
            }
            if(e.markers.isSelected()){
                p.setFont(new Font(Font.SANS_SERIF,Font.BOLD,13));
                for(int s=0;s<2;s++)if(side==2||side==s)for(int k=0;k<4;k++){
                    SectionTrack.Estimate mark=e.estimate(s,k);if(mark==null)continue;Point2D.Double a=mark.xy;
                    if(side==2&&s==1&&!e.before.isSelected())a=e.j().mapped(a);
                    int x=disp(a.x,w),y=disp(a.y,w);
                    boolean stopped=mark.reached!=e.j().view[s];
                    p.setStroke(mark.manual?new BasicStroke(1.7f):new BasicStroke(1.6f,BasicStroke.CAP_BUTT,BasicStroke.JOIN_ROUND,1,new float[]{3,2},0));
                    p.setColor(side==2?(s==0?Color.MAGENTA:Color.GREEN):(stopped?Color.ORANGE:k==3?Color.CYAN:Color.YELLOW));
                    if(s==0){p.drawLine(x-7,y,x+7,y);p.drawLine(x,y-7,x,y+7);}else p.drawOval(x-6,y-6,12,12);
                    if(side<2||s==0)p.drawString(""+(k+1)+(k==3?"*":"")+(stopped?"?":""),x+8,y-5);
                    if(e.selectedSide==s&&e.selectedSlot==k){p.setColor(Color.WHITE);p.setStroke(new BasicStroke(1));p.drawRect(x-9,y-9,18,18);}
                }
            }
            if(side==2&&!e.before.isSelected()&&(turning||e.pivotMode||!Double.isNaN(e.j().pivotX))){
                Point2D.Double pivot=e.j().pivot();int x=disp(pivot.x,w),y=disp(pivot.y,w);p.setColor(Color.ORANGE);p.setStroke(new BasicStroke(1.5f));
                p.drawPolygon(new int[]{x-5,x,x+5,x},new int[]{y,y-5,y,y+5},4);
            }
            p.dispose();
        }
    }
}
