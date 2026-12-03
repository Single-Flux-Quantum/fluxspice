* MIT-LL SFQ5ee Superconducting Standard Cell Library (Official ColdFlux RSFQlib v2.1 PTL)
* Schematic-level PTL-interfaced cells calibrated to MIT-LL SFQ5ee (Jc = 10 kA/cm2, Vg = 2.8 mV)
* Core primitive topologies (SPLIT, JTLT, DFFT, NOTT, AND2T, OR2T, XORT, XNORT):
*   Copyright (c) 2018-2021 Lieze Schindler, Stellenbosch University (MIT License, ColdFlux v2.1)
* Compound stage-aligned macro wrappers (AO21T..FAT): verified with FluxSPICE & Release JoSIM.
* Models:
.model jjmit jj(rtype=1, vg=2.8mV, cap=0.07pF, r0=160, rN=16, icrit=0.1mA)

.subckt SPLIT_CORE A BIAS Q0 Q1 GND
.param Phi0=2.067833848E-15
.param B0=1
.param Ic0=0.0001
.param IcRs=100u*6.859904418
.param B0Rs=IcRs/Ic0*B0
.param Rsheet=2 
.param Lsheet=1.13e-12 
.param LP=0.2p
.param IC=2.5
.param ICreceive=1.6
.param ICtrans=2.5
.param Lptl=2p
.param BiasCoef=0.7
.param RD=1.36
.param B1=1.6
.param B2=1.67
.param B3=2.5
.param B4=2.5
.param IB1=225u
.param IB2=185u
.param IB3=185u
.param L1=Lptl
.param L2=(Phi0/(2*B1*Ic0))/2
.param L3=(Phi0/(2*B1*Ic0))/2
.param L4=(Phi0/(2*B2*Ic0))/2
.param L5=(Phi0/(2*B2*Ic0))/2
.param L6=Lptl
.param L7=(Phi0/(2*B2*Ic0))/2
.param L8=Lptl
.param RB1=B0Rs/B1
.param RB2=B0Rs/B2
.param RB3=B0Rs/B3
.param RB4=B0Rs/B4
.param LRB1=(RB1/Rsheet)*Lsheet
.param LRB2=(RB2/Rsheet)*Lsheet
.param LRB3=(RB3/Rsheet)*Lsheet
.param LRB4=(RB4/Rsheet)*Lsheet
IB1 0 4 pwl(0 0 5p IB1)
IB2 0 8 pwl(0 0 5p IB2)
IB3 0 11 pwl(0 0 5p IB3)
B1 2 0 jjmit area=B1
B2 5 0 jjmit area=B2
B3 8 0 jjmit area=B3
B4 11 0 jjmit area=B4
L1 a 2 1.515E-12
L2 2 4 2.836E-12
L3 4 5 2.85E-12
L4 5 7 2.68E-12
L5 7 8 2.699E-12
L6 8 10 2.364E-12
L7 7 11 2.704E-12
L8 11 13 2.369E-12
RB1 2 0 RB1
RB2 5 0 RB2
RB3 8 0 RB3
RB4 11 0 RB4
RD1 13 q0 RD
RD2 10 q1 RD
.ends SPLIT_CORE
.subckt SPLIT A Q1 Q2
X_CORE A bias_nc Q1 Q2 0 SPLIT_CORE
.ends SPLIT

.subckt JTLT_CORE A BIAS Q GND
.param Phi0=2.067833848E-15
.param B0=1
.param Ic0=0.0001
.param IcRs=100u*6.859904418
.param B0Rs=IcRs/Ic0*B0
.param Rsheet=2 
.param Lsheet=1.13e-12 
.param LP=0.2p
.param ICreceive=1.6
.param ICtrans=2.5
.param Lptl=2p
.param LB=2p
.param BiasCoef=0.7
.param RD=1.36
.param B1=ICreceive
.param B2=ICtrans/1.25
.param B3=ICtrans
.param IB1=B1*Ic0*BiasCoef
.param IB2=(B2+B3)*Ic0*BiasCoef
.param L1=Lptl
.param L2=Phi0/(2*B1*Ic0)
.param L3=(Phi0/(2*B2*Ic0))/2
.param L4=L3
.param L5=Lptl
.param LP1=LP
.param LP2=LP
.param LP3=LP
.param LB1=LB
.param LB2=LB
.param RB1=B0Rs/B1   
.param RB2=B0Rs/B2
.param RB3=B0Rs/B3
.param LRB1=(RB1/Rsheet)*Lsheet+LP
.param LRB2=(RB2/Rsheet)*Lsheet+LP
.param LRB3=(RB3/Rsheet)*Lsheet+LP
B1 6 0 jjmit area=B1
B2 9 0 jjmit area=B2
B3 12 0 jjmit area=B3
IB1 0 18 pwl(0 0 5p IB1)
IB2 0 19 pwl(0 0 5p IB2)
L1 a 6 L1
L2 6 9 L2
L3 9 16 L3
L4 16 12 L4
L5 12 17 L5
LB1 6 18 LB1
LB2 16 19 LB2
RB1 6 0 RB1
RB2 9 0 RB2
RB3 12 0 RB3
RD 17 q RD
.ends JTLT_CORE
.subckt JTLT A Q
X_CORE A bias_nc Q 0 JTLT_CORE
.ends JTLT

.subckt DFFT_CORE A BIAS CLK Q GND
.param Phi0=2.067833848E-15
.param B0=1
.param Ic0=0.0001
.param IcRs=100u*6.859904418
.param B0Rs=IcRs/Ic0*B0
.param Rsheet=2 
.param Lsheet=1.13e-12 
.param LP=0.2p
.param IC=2.5
.param ICreceive=2.0
.param ICtrans=2.5
.param Lptl=2p
.param LB=2p
.param BiasCoef=0.7
.param RD=1.36
.param B1=ICreceive
.param B2=IC
.param B3=IC/1.4
.param B4=IC
.param B5=IC
.param B6=ICreceive
.param B7=IC
.param B8=IC/1.4
.param B9=IC
.param B10=ICtrans
.param IB1=BiasCoef*(B1*Ic0+B2*Ic0)
.param IB2=IC*Ic0
.param IB3=BiasCoef*(B6*Ic0+B7*Ic0)
.param IB4=BiasCoef*(B9*Ic0+B10*Ic0)
.param L1=Lptl
.param L2=(Phi0/(2*B1*Ic0))/2
.param L3=(Phi0/(2*B1*Ic0))/2
.param L4=Phi0/(2*B2*Ic0)
.param L5=Phi0/(B4*Ic0)
.param L6=Lptl
.param L7=(Phi0/(2*B6*Ic0))/2
.param L8=(Phi0/(2*B6*Ic0))/2
.param L9=Phi0/(2*B7*Ic0)
.param L10=Phi0/(2*B5*Ic0)
.param L11=(Phi0/(2*B9*Ic0))/2
.param L12=(Phi0/(2*B9*Ic0))/2
.param L13=Lptl
.param RB1=B0Rs/B1   
.param RB2=B0Rs/B2
.param RB3=B0Rs/B3
.param RB4=B0Rs/B4
.param RB5=B0Rs/B5
.param RB6=B0Rs/B6
.param RB7=B0Rs/B7
.param RB8=B0Rs/B8
.param RB9=B0Rs/B9
.param RB10=B0Rs/B10
.param LRB1=(RB1/Rsheet)*Lsheet+LP
.param LRB2=(RB2/Rsheet)*Lsheet+LP
.param LRB3=(RB3/Rsheet)*Lsheet+LP
.param LRB4=(RB4/Rsheet)*Lsheet+LP
.param LRB5=(RB5/Rsheet)*Lsheet+LP 
.param LRB6=(RB6/Rsheet)*Lsheet+LP
.param LRB7=(RB7/Rsheet)*Lsheet+LP 
.param LRB8=(RB8/Rsheet)*Lsheet+LP
.param LRB9=(RB9/Rsheet)*Lsheet+LP
.param LRB10=(RB10/Rsheet)*Lsheet+LP
.param LP1=LP
.param LP2=LP
.param LP4=LP
.param LP5=LP
.param LP6=LP
.param LP7=LP
.param LP9=LP
.param LP10=LP
.param LB1=LB
.param LB2=LB
.param LB3=LB
.param LB4=LB
IB1 0 5 pwl(0 0 5p IB1)
IB2 0 11 pwl(0 0 5p IB2)
IB3 0 18 pwl(0 0 5p IB3)
IB4 0 25 pwl(0 0 5p IB4)
B1 2 0 jjmit area=B1
B2 6 0 jjmit area=B2
B3 8 9 jjmit area=B3
B4 9 0 jjmit area=B4
B5 12 0 jjmit area=B5
B6 15 0 jjmit area=B6
B7 19 0 jjmit area=B7
B8 21 12 jjmit area=B8
B9 22 0 jjmit area=B9
B10 26 0 jjmit area=B10
L1 a 2 L1
L2 2 4 L2
L3 4 6 L3
L4 6 8 L4
L5 9 12 L5
L6 clk 15 L6
L7 15 17 L7
L8 17 19 L8
L9 19 21 L9
L10 12 22 L10
L11 22 24 L11
L12 24 26 L12
L13 26 28 L13
LB1 4 5 LB1
LB2 9 11 LB2
LB3 17 18 LB3
LB4 24 25 LB4
RB1 2 0 RB1
RB2 6 0 RB2
RB3 8 9 RB3
RB4 9 0 RB4
RB5 12 0 RB5
RB6 15 0 RB6
RB7 19 0 RB7
RB8 21 12 RB8
RB9 22 0 RB9
RB10 26 0 RB10
RD 28 q RD
.ends DFFT_CORE
.subckt DFFT D CLK Q
X_CORE D bias_nc CLK Q 0 DFFT_CORE
.ends DFFT

.subckt NOTT_CORE A BIAS CLK Q GND
.param B0=1
.param Ic0=0.0001
.param IcRs=100u*6.859904418
.param B0Rs=IcRs/Ic0*B0
.param Rsheet=2 
.param Lsheet=1.13e-12 
.param RD=1.36
.param LB=0.2p
.param Lptl=2p
.param LP=0.5p
.param B1=1.26
.param B2=1.42
.param B3=1.72 
.param B4=1.22
.param B5=0.77
.param B6=1.40
.param B7=2.5
.param B8=2
.param B9=1.35
.param B10=1.04 
.param B11=1.41
.param B12=2.5
.param IB1=173u
.param IB2=123u
.param IB3=230u
.param IB4=112u
.param IB5=112u
.param IB6=108u
.param IB7=187u
.param LB1=LB
.param LB2=LB
.param LB3=LB
.param LB4=LB
.param LB5=LB
.param LB6=LB
.param LB7=LB
.param L1=Lptl
.param L2=4.4718p
.param L3=2.6117p
.param L4=1.1676p
.param L5=2.6532p 
.param L7=3.1681p
.param L8=0.86946p
.param L9=Lptl
.param L10=2.5468p
.param L11=2.1566p
.param L12=0.99180p
.param L13=3.286p
.param L14=6.5962p
.param L15=0.42413p
.param L16=2.2847p
.param L17=0.49986p 
.param L18=0.28417p
.param L19=7.3651p
.param L20=0.74611p
.param L21=4.5195p
.param L22=Lptl
.param RB1=B0Rs/B1
.param RB2=B0Rs/B2
.param RB3=B0Rs/B3
.param RB4=B0Rs/B4
.param RB5=B0Rs/B5
.param RB6=B0Rs/B6
.param RB7=B0Rs/B7
.param RB8=B0Rs/B8
.param RB9=B0Rs/B9
.param RB10=B0Rs/B10
.param RB11=B0Rs/B11
.param RB12=B0Rs/B12
.param LRB1=(RB1/Rsheet)*Lsheet
.param LRB2=(RB2/Rsheet)*Lsheet
.param LRB3=(RB3/Rsheet)*Lsheet
.param LRB4=(RB4/Rsheet)*Lsheet
.param LRB5=(RB5/Rsheet)*Lsheet
.param LRB6=(RB6/Rsheet)*Lsheet
.param LRB7=(RB7/Rsheet)*Lsheet
.param LRB8=(RB8/Rsheet)*Lsheet
.param LRB9=(RB9/Rsheet)*Lsheet
.param LRB10=(RB10/Rsheet)*Lsheet
.param LRB11=(RB11/Rsheet)*Lsheet
.param LRB12=(RB12/Rsheet)*Lsheet
B1 2 0 jjmit area=B1
B2 6 0 jjmit area=B2
B3 10 0 jjmit area=B3
B4 15 14 jjmit area=B4
B5 15 31 jjmit area=B5
B6 17 0 jjmit area=B6
B7 21 0 jjmit area=B7
B8 25 0 jjmit area=B8
B9 29 30 jjmit area=B9
B10 32 0 jjmit area=B10
B11 36 0 jjmit area=B11
B12 38 0 jjmit area=B12
IB1 0 5 pwl(0 0 5p IB1)
IB2 0 9 pwl(0 0 5p IB2)
IB3 0 20 pwl(0 0 5p IB3)
IB4 0 24 pwl(0 0 5p IB4)
IB5 0 28 pwl(0 0 5p IB5)
IB6 0 35 pwl(0 0 5p IB6)
IB7 0 39 pwl(0 0 5p IB7)
L1 a 2 L1
L2 2 4 L2
L3 4 6 L3
L4 6 8 L4
L5 8 10 L5
L7 10 13 L7
L8 10 14 L8
L9 clk 17 L9
L10 17 19 L10
L11 19 21 L11
L12 21 23 L12
L13 23 25 L13
L14 25 27 L14
L15 27 15 L15
L16 25 29 L16
L17 30 31 L17
L18 30 32 L18
L19 32 34 L19
L20 34 36 L20
L21 36 38 L21
L22 38 41 L22
RN 13 0 3.54
RD 41 q RD
LB1 4 5 LB1
LB2 8 9 LB2
LB3 19 20 LB3
LB4 23 24 LB4
LB5 27 28 LB5
LB6 34 35 LB6
LB7 38 39 LB7
RB1 2 0 RB1
RB2 6 0 RB2
RB3 10 0 RB3
RB4 14 15 RB4
RB5 15 31 RB5
RB6 17 0 RB6
RB7 21 0 RB7
RB8 25 0 RB8
RB9 29 30 RB9
RB10 32 0 RB10
RB11 36 0 RB11
RB12 38 0 RB12
.ends NOTT_CORE
.subckt NOTT A CLK Q
X_CORE A bias_nc CLK Q 0 NOTT_CORE
.ends NOTT

.subckt AND2T_CORE A B BIAS CLK Q GND
.param B0=1.0
.param Ic0=0.0001
.param IcRs=100u*6.859904418
.param B0Rs=IcRs/Ic0*B0
.param Rsheet=2 
.param Lsheet=1.13e-12 
.param RD=1.36
.param LB=0.2p
.param Lptl=2p
.param LP=0.2p
.param B1=0.88
.param B2=1.76
.param B3=1.32
.param B4=1.13 
.param B5=1.53
.param B6=0.90
.param B7=1.50
.param B8=1.76
.param B9=B1
.param B10=B2
.param B11=B3
.param B12=B4
.param B13=B5
.param B14=1.26
.param B15=2.04
.param B16=2.27
.param IB1=131u
.param IB2=113u
.param IB3=128u
.param IB4=179u
.param IB5=IB1
.param IB6=IB2
.param IB7=63u
.param IB8=214u
.param L1=Lptl
.param L2=2.23p
.param L3=1.9325p
.param L4=6.105p
.param L5=1.2909p
.param L6=2.58p
.param L7=1.1464p
.param L8=Lptl
.param L9=1.9428p
.param L10=0.2p
.param L11=1.9932p
.param L13=Lptl
.param L14=2.23p
.param L15=1.9325p
.param L16=6.105p
.param L17=1.2909p
.param L18=2.58p
.param L19=1.1464p
.param L20=0.9p
.param L21=0.2p
.param L22=2.925p
.param L23=4.644p
.param L24=Lptl
.param LB1=LB
.param LB2=LB
.param LB3=LB
.param LB4=LB
.param LB5=LB
.param LB6=LB
.param LB7=LB
.param LB8=LB
.param LP1=LP
.param LP2=LP
.param LP3=LP
.param LP6=LP
.param LP7=LP
.param LP8=LP
.param LP9=LP
.param LP10=LP
.param LP11=LP
.param LP14=LP
.param LP15=LP
.param LP16=LP
.param RB1=B0Rs/B1
.param RB2=B0Rs/B2
.param RB3=B0Rs/B3
.param RB4=B0Rs/B4
.param RB5=B0Rs/B5
.param RB6=B0Rs/B6
.param RB7=B0Rs/B7
.param RB8=B0Rs/B8
.param RB9=B0Rs/B9
.param RB10=B0Rs/B10
.param RB11=B0Rs/B11
.param RB12=B0Rs/B12
.param RB13=B0Rs/B13
.param RB14=B0Rs/B14
.param RB15=B0Rs/B15
.param RB16=B0Rs/B16
.param LRB1=(RB1/Rsheet)*Lsheet
.param LRB2=(RB2/Rsheet)*Lsheet
.param LRB3=(RB3/Rsheet)*Lsheet
.param LRB4=(RB4/Rsheet)*Lsheet
.param LRB5=(RB5/Rsheet)*Lsheet
.param LRB6=(RB6/Rsheet)*Lsheet
.param LRB7=(RB7/Rsheet)*Lsheet
.param LRB8=(RB8/Rsheet)*Lsheet
.param LRB9=(RB9/Rsheet)*Lsheet
.param LRB10=(RB10/Rsheet)*Lsheet
.param LRB11=(RB11/Rsheet)*Lsheet
.param LRB12=(RB12/Rsheet)*Lsheet
.param LRB13=(RB13/Rsheet)*Lsheet
.param LRB14=(RB14/Rsheet)*Lsheet
.param LRB15=(RB15/Rsheet)*Lsheet
.param LRB16=(RB16/Rsheet)*Lsheet
B1 2 0 jjmit area=B1
B2 5 0 jjmit area=B2
B3 9 0 jjmit area=B3
B4 11 13 jjmit area=B4
B5 12 38 jjmit area=B5
B6 15 0 jjmit area=B6
B7 20 0 jjmit area=B7
B8 24 0 jjmit area=B8
B9 26 0 jjmit area=B9
B10 29 0 jjmit area=B10
B11 33 0 jjmit area=B11
B12 36 35 jjmit area=B12
B13 38 37 jjmit area=B13
B14 39 0 jjmit area=B14
B15 43 0 jjmit area=B15
B16 45 0 jjmit area=B16
IB1 0 3 pwl(0 0 5p IB1)
IB2 0 8 pwl(0 0 5p IB2)
IB3 0 16 pwl(0 0 5p IB3)
IB4 0 21 pwl(0 0 5p IB4)
IB5 0 27 pwl(0 0 5p IB5)
IB6 0 32 pwl(0 0 5p IB6)
IB7 0 42 pwl(0 0 5p IB7)
IB8 0 46 pwl(0 0 5p IB8)
LB1 2 3 LB1
LB2 7 8 LB2
LB3 15 16 LB3
LB4 20 21 LB4
LB5 26 27 LB5
LB6 31 32 LB6
LB7 41 42 LB7
LB8 45 46 LB8
L1 a 2 L1
L2 2 5 L2
L3 5 7 L3
L4 7 9 L4
L5 9 11 L5
L6 11 12 L6
L7 13 24 L7
L8 clk 15 L8
L9 15 20 L9
L11 20 24 L11
L13 b 26 L13
L14 26 29 L14
L15 29 31 L15
L16 31 33 L16
L17 33 35 L17
L18 35 37 L18
L19 36 24 L19
L20 38 39 L20
L21 39 41 L21
L22 41 43 L22
L23 43 45 L23
L24 45 48 L24
RD 48 q RD
RB1 2 0 RB1
RB2 5 0 RB2
RB3 9 0 RB3
RB4 11 13 RB4
RB5 12 38 RB5
RB6 15 0 RB6
RB7 20 0 RB7
RB8 24 0 RB8
RB9 26 0 RB9
RB10 29 0 RB10
RB11 33 0 RB11
RB12 35 36 RB12
RB13 37 38 RB13
RB14 39 0 RB14
RB15 43 0 RB15
RB16 45 0 RB16
.ends AND2T_CORE
.subckt AND2T A B CLK Q
X_CORE A B bias_nc CLK Q 0 AND2T_CORE
.ends AND2T

.subckt OR2T_CORE A B BIAS CLK Q GND
.param B0=1
.param Ic0=0.0001
.param IcRs=100u*6.859904418
.param B0Rs=IcRs/Ic0*B0
.param Rsheet=2 
.param Lsheet=1.13e-12 
.param LP=0.2p
.param Lptl=2p
.param LB=2p
.param RD=1.36
.param B1=1.17
.param B2=1.95
.param B3=1.31
.param B4=1.17
.param B5=1.95
.param B6=1.31
.param B7=2.20
.param B8=1.72
.param B9=0.81
.param B10=0.75
.param B11=0.63
.param B12=1.40
.param B13=1.62
.param B14=1.9
.param IB1=141u
.param IB2=141u
.param IB3=328u
.param IB4=81u
.param IB5=98u
.param IB6=81u
.param IB7=177u
.param L1=Lptl
.param L2=2.0822p
.param L3=2.6809p
.param L4=1.3486p
.param L5=Lptl
.param L6=2.0822p
.param L7=2.6809p
.param L8=1.3486p	
.param L10=1.8890p
.param L12=5.4916p
.param L13=Lptl
.param L14=3.3652p
.param L15=4.0267p	
.param L16=0.7p
.param L17=1.5727p
.param L18=2.0776p
.param L19=0.885p
.param L20=4.2904p	
.param L21=Lptl
.param LB1=LB
.param LB2=LB
.param LB3=LB
.param LB4=LB
.param LB5=LB
.param LB6=LB
.param LB7=LB
.param LP1=LP
.param LP2=LP
.param LP4=LP
.param LP5=LP
.param LP8=LP
.param LP9=LP
.param LP10=LP
.param LP12=LP
.param LP13=LP
.param LP14=LP
.param RB1=B0Rs/B1   
.param RB2=B0Rs/B2
.param RB3=B0Rs/B3
.param RB4=B0Rs/B4
.param RB5=B0Rs/B5
.param RB6=B0Rs/B6
.param RB7=B0Rs/B7
.param RB8=B0Rs/B8
.param RB9=B0Rs/B9
.param RB10=B0Rs/B10
.param RB11=B0Rs/B11   
.param RB12=B0Rs/B12
.param RB13=B0Rs/B13
.param RB14=B0Rs/B14
.param LRB1=(RB1/Rsheet)*Lsheet+LP
.param LRB2=(RB2/Rsheet)*Lsheet+LP
.param LRB3=(RB3/Rsheet)*Lsheet+LP
.param LRB4=(RB4/Rsheet)*Lsheet+LP
.param LRB5=(RB5/Rsheet)*Lsheet+LP 
.param LRB6=(RB6/Rsheet)*Lsheet+LP
.param LRB7=(RB7/Rsheet)*Lsheet+LP 
.param LRB8=(RB8/Rsheet)*Lsheet+LP
.param LRB9=(RB9/Rsheet)*Lsheet+LP
.param LRB10=(RB10/Rsheet)*Lsheet+LP
.param LRB11=(RB11/Rsheet)*Lsheet+LP
.param LRB12=(RB12/Rsheet)*Lsheet+LP
.param LRB13=(RB13/Rsheet)*Lsheet+LP
.param LRB14=(RB14/Rsheet)*Lsheet+LP
B1 2 0 jjmit area=B1
B2 6 0 jjmit area=B2
B3 6 8 jjmit area=B3
B4 11 0 jjmit area=B4
B5 15 0 jjmit area=B5
B6 15 43 jjmit area=B6
B7 19 22 jjmit area=B7
B8 22 0 jjmit area=B8
B9 26 0 jjmit area=B9
B10 30 0 jjmit area=B10
B11 32 24 jjmit area=B11
B12 33 0 jjmit area=B12
B13 37 0 jjmit area=B13
B14 39 0 jjmit area=B14
IB1 0 5 pwl(0 0 5p IB1)
IB2 0 14 pwl(0 0 5p IB2)
IB3 0 18 pwl(0 0 5p IB3)
IB4 0 23 pwl(0 0 5p IB4)
IB5 0 29 pwl(0 0 5p IB5)
IB6 0 36 pwl(0 0 5p IB6)
IB7 0 40 pwl(0 0 5p IB7)
L1 a 2 L1
L2 2 4 L2
L3 4 6 L3
L4 8 9 L4
L5 b 11 L5
L6 11 13 L6
L7 13 15 L7
L8 43 9 L8
L10 9 19 L10
L12 22 24 L12
L13 clk 26 L13
L14 26 28 L14
L15 28 30 L15
L16 30 32 L16
L17 24 33 L17
L18 33 35 L18
L19 35 37 L19
L20 37 39 L20
L21 39 42 L21
RD 42 q RD
LB1 4 5 LB1
LB2 13 14 LB2
LB3 9 18 LB3
LB4 22 23 LB4
LB5 28 29 LB5
LB6 35 36 LB6
LB7 39 40 LB7
RB1 2 0 RB1
RB2 6 0 RB2
RB3 6 8 RB3
RB4 11 0 RB4
RB5 15 0 RB5
RB6 15 43 RB6
RB7 19 22 RB7
RB8 22 0 RB8
RB9 26 0 RB9
RB10 30 0 RB10
RB11 32 24 RB11
RB12 33 0 RB12
RB13 37 0 RB13
RB14 39 0 RB14
.ends OR2T_CORE
.subckt OR2T A B CLK Q
X_CORE A B bias_nc CLK Q 0 OR2T_CORE
.ends OR2T

.subckt XORT_CORE A B BIAS CLK Q GND
.param B0=1
.param Ic0=0.0001
.param IcRs=100u*6.859904418
.param B0Rs=IcRs/Ic0*B0
.param Rsheet=2 
.param Lsheet=1.13e-12 
.param Lptl=2p
.param LB=2p
.param LP=0.5p
.param B1=1.21
.param B2=1.16
.param B3=0.90
.param B4=2.80
.param B5=1.92
.param B6=B1
.param B7=B2 
.param B8=B3
.param B9=B4
.param B10=B5
.param B11=0.72
.param B12=0.77
.param B13=0.83
.param B14=1.69
.param B15=1.29 
.param B16=1.49
.param B17=0.93
.param B18=1.37 
.param IB1=230u
.param IB2=89u
.param IB3=IB1
.param IB4=IB2
.param IB5=132u
.param IB6=178u
.param IB7=134u
.param IB8=66u
.param L1=Lptl
.param L2=2.1529p
.param L3=1.9729p
.param L4=2.3966p 
.param L5=1.6354p 
.param L6=2.2793p
.param L7=L1
.param L8=L2
.param L9=L3
.param L10=L4
.param L11=L5
.param L12=L6
.param L13=Lptl
.param L14=2.2381p
.param L15=2.0205p 
.param L16=2.0178p
.param L17=1.8033p
.param L18=2.2246p
.param L19=1.7515p
.param L20=3.8658p
.param L21=Lptl
.param RB1=B0Rs/B1
.param RB2=B0Rs/B2
.param RB3=B0Rs/B3
.param RB4=B0Rs/B4
.param RB5=B0Rs/B5
.param RB6=B0Rs/B6
.param RB7=B0Rs/B7
.param RB8=B0Rs/B8
.param RB9=B0Rs/B9
.param RB10=B0Rs/B10
.param RB11=B0Rs/B11
.param RB12=B0Rs/B12
.param RB13=B0Rs/B13
.param RB14=B0Rs/B14
.param RB15=B0Rs/B15
.param RB16=B0Rs/B16
.param RB17=B0Rs/B17
.param RB18=B0Rs/B18
.param LRB1=(RB1/Rsheet)*Lsheet
.param LRB2=(RB2/Rsheet)*Lsheet
.param LRB3=(RB3/Rsheet)*Lsheet
.param LRB4=(RB4/Rsheet)*Lsheet
.param LRB5=(RB5/Rsheet)*Lsheet
.param LRB6=(RB6/Rsheet)*Lsheet
.param LRB7=(RB7/Rsheet)*Lsheet
.param LRB8=(RB8/Rsheet)*Lsheet
.param LRB9=(RB9/Rsheet)*Lsheet
.param LRB10=(RB10/Rsheet)*Lsheet
.param LRB11=(RB11/Rsheet)*Lsheet
.param LRB12=(RB12/Rsheet)*Lsheet
.param LRB13=(RB13/Rsheet)*Lsheet
.param LRB14=(RB14/Rsheet)*Lsheet
.param LRB15=(RB15/Rsheet)*Lsheet
.param LRB16=(RB16/Rsheet)*Lsheet
.param LRB17=(RB17/Rsheet)*Lsheet
.param LRB18=(RB18/Rsheet)*Lsheet
.param LB1=LB
.param LB2=LB
.param LB3=LB
.param LB4=LB
.param LB5=LB
.param LB6=LB
.param LB7=LB
.param LB8=LB
.param LP1=LP
.param LP2=LP
.param LP3=LP
.param LP4=LP
.param LP6=LP
.param LP7=LP
.param LP8=LP
.param LP9=LP
.param LP11=LP
.param LP12=LP
.param LP13=LP
.param LP14=LP
.param LP17=LP
.param LP18=LP
B1 2 0 jjmit area=B1
B2 6 0 jjmit area=B2
B3 8 0 jjmit area=B3
B4 10 0 jjmit area=B4
B5 10 13 jjmit area=B5
B6 16 0 jjmit area=B6
B7 20 0 jjmit area=B7
B8 22 0 jjmit area=B8
B9 24 0 jjmit area=B9
B10 24 27 jjmit area=B10
B11 32 0 jjmit area=B11
B12 36 0 jjmit area=B12
B13 38 0 jjmit area=B13
B14 40 0 jjmit area=B14
B15 40 43 jjmit area=B15
B16 29 30 jjmit area=B16
B17 30 0 jjmit area=B17
B18 45 0 jjmit area=B18
IB1 0 5 pwl(0 0 5p IB1)
IB2 0 12 pwl(0 0 5p IB2)
IB3 0 19 pwl(0 0 5p IB3)
IB4 0 26 pwl(0 0 5p IB4)
IB5 0 35 pwl(0 0 5p IB5)
IB6 0 42 pwl(0 0 5p IB6)
IB7 0 28 pwl(0 0 5p IB7)
IB8 0 47 pwl(0 0 5p IB8)
L1 a 2 L1
L2 2 4 L2
L3 4 6 L3
L4 6 8 L4
L5 8 10 L5
L6 13 14 L6
L7 b 16 L7
L8 16 18 L8
L9 18 20 L9
L10 20 22 L10
L11 22 24 L11
L12 27 14 L12
L13 clk 32 L13
L14 32 34 L14
L15 34 36 L15
L16 36 38 L16
L17 38 40 L17
L18 43 30 L18
L19 14 29 L19
L20 30 45 L20
L21 45 48 L21
LB1 4 5 LB1
LB2 10 12 LB2
LB3 18 19 LB3
LB4 24 26 LB4
LB5 34 35 LB5
LB6 40 42 LB6
LB7 14 28 LB7
LB8 45 47 LB8
RD 48 q 1.36
RB1 2 0 RB1
RB2 6 0 RB2
RB3 8 0 RB3
RB4 10 0 RB4
RB5 10 13 RB5
RB6 16 0 RB6
RB7 20 0 RB7
RB8 22 0 RB8
RB9 24 0 RB9
RB10 24 27 RB10
RB11 32 0 RB11
RB12 36 0 RB12
RB13 38 0 RB13
RB14 40 0 RB14
RB15 40 43 RB15
RB16 29 30 RB16
RB17 30 0 RB17
RB18 45 0 RB18
.ends XORT_CORE
.subckt XORT A B CLK Q
X_CORE A B bias_nc CLK Q 0 XORT_CORE
.ends XORT

.subckt XNORT_CORE A B BIAS CLK Q GND
.param Phi0=2.067833848E-15
.param B0=1
.param Ic0=0.0001
.param IcRs=100u*6.859904418
.param B0Rs=IcRs/Ic0*B0
.param Rsheet=2 
.param Lsheet=1.13e-12 
.param LP=0.2p
.param IC=2.5
.param Lptl=2p
.param LB=2p
.param BiasCoef=0.7
.param B1=2.0
.param B2=2.74
.param B3=2.23
.param B4=B1
.param B5=B2
.param B6=B3
.param B7=2.40
.param B8=3.29
.param B9=2.0
.param B10=2.42
.param B11=1.36
.param B12=2.40
.param B13=2.28
.param B14=1.75
.param B15=1.07
.param B16=1.54
.param B17=1.64
.param B18=2.5
.param IB1=195E-6
.param IB2=168E-6
.param IB3=IB1
.param IB4=IB2
.param IB5=175E-6
.param IB6=195E-6
.param IB7=60E-6
.param IB8=262E-6
.param IB9=53E-6
.param IB10=175E-6
.param L1=Lptl
.param L2=2.10e-12
.param L3=1p
.param L4=4.12e-12
.param L5=L1
.param L6=L2
.param L7=L3
.param L8=L4
.param L9=1p
.param L10=Lptl
.param L11=3.11e-12
.param L12=1.07E-12
.param L13=1.01E-12
.param L14=2.45e-12
.param L15=1.83e-12
.param L16=1.12e-12
.param L17=4.32e-12
.param L18=1.6p
.param L20=1.06E-12
.param L21=0.55E-12
.param L22=5.40e-12
.param L23=1.18e-12
.param L24=2.78e-12
.param L25=Lptl
.param RD=1.36
.param RB1=B0Rs/B1       
.param RB2=B0Rs/B2       
.param RB3=B0Rs/B3          
.param RB4=B0Rs/B4         
.param RB5=B0Rs/B5         
.param RB6=B0Rs/B6          
.param RB7=B0Rs/B7
.param RB8=B0Rs/B8         
.param RB9=B0Rs/B9         
.param RB10=B0Rs/B10
.param RB11=B0Rs/B11
.param RB12=B0Rs/B12
.param RB13=B0Rs/B13
.param RB14=B0Rs/B14
.param RB15=B0Rs/B15
.param RB16=B0Rs/B16
.param RB17=B0Rs/B17
.param RB18=B0Rs/B18
.param LRB1=(RB1/Rsheet)*Lsheet
.param LRB2=(RB2/Rsheet)*Lsheet
.param LRB3=(RB3/Rsheet)*Lsheet
.param LRB4=(RB4/Rsheet)*Lsheet
.param LRB5=(RB5/Rsheet)*Lsheet
.param LRB6=(RB6/Rsheet)*Lsheet
.param LRB7=(RB7/Rsheet)*Lsheet
.param LRB8=(RB8/Rsheet)*Lsheet
.param LRB9=(RB9/Rsheet)*Lsheet
.param LRB10=(RB10/Rsheet)*Lsheet
.param LRB11=(RB11/Rsheet)*Lsheet
.param LRB12=(RB12/Rsheet)*Lsheet
.param LRB13=(RB13/Rsheet)*Lsheet
.param LRB14=(RB14/Rsheet)*Lsheet
.param LRB15=(RB15/Rsheet)*Lsheet
.param LRB16=(RB16/Rsheet)*Lsheet
.param LRB17=(RB17/Rsheet)*Lsheet
.param LRB18=(RB18/Rsheet)*Lsheet
B1 1 0 jjmit area=B1
B2 3 0 jjmit area=B2
B3 5 6 jjmit area=B3
B4 8 0 jjmit area=B4
B5 10 0 jjmit area=B5
B6 12 13 jjmit area=B6
B7 14 15 jjmit area=B7
B8 15 0 jjmit area=B8
B9 17 0 jjmit area=B9
B10 19 0 jjmit area=B10
B11 22 15 jjmit area=B11
B12 23 0 jjmit area=B12
B13 26 0 jjmit area=B13
B14 29 34 jjmit area=B14
B15 34 31 jjmit area=B15
B16 28 33 jjmit area=B16
B17 35 0 jjmit area=B17
B18 37 0 jjmit area=B18
IB1 0 1 pwl(0 0 5p IB1)
IB2 0 6 pwl(0 0 5p IB2)
IB3 0 8 pwl(0 0 5p IB3)
IB4 0 13 pwl(0 0 5p IB4)
IB5 0 17 pwl(0 0 5p IB5)
IB6 0 19 pwl(0 0 5p IB6)
IB7 0 25 pwl(0 0 5p IB7)
IB8 0 34 pwl(0 0 5p IB8)
IB9 0 35 pwl(0 0 5p IB9)
IB10 0 37 pwl(0 0 5p IB10)
L1 a 1 L1
L2 1 3 L2
L3 3 5 L3
L4 6 7 L4
L5 b 8 L5
L6 8 10 L6
L7 10 12 L7
L8 13 7 L8
L9 7 14 L9
L10 clk 17 L10
L11 17 19 L11
L12 19 21 L12
L13 21 22 L13
L14 21 23 L14
L15 23 25 L15
L16 25 26 L16
L17 26 28 L17
L18 15 29 L18
L20 31 32 L20
L21 33 32 L21
L22 34 28 L22
L23 32 35 L23
L24 35 37 L24
L25 37 39 L25
RD 39 q RD
RB1 1 0 RB1
RB2 3 0 RB2
RB3 5 6 RB3
RB4 8 0 RB4
RB5 10 0 RB5
RB6 12 13 RB6
RB7 14 15 RB7
RB8 15 0 RB8
RB9 17 0 RB9
RB10 19 0 RB10
RB11 22 15 RB11
RB12 23 0 RB12
RB13 26 0 RB13
RB14 29 34 RB14
RB15 34 31 RB15
RB16 28 33 RB16
RB17 35 0 RB17
RB18 37 0 RB18
.ends XNORT_CORE
.subckt XNORT A B CLK Q
X_CORE A B bias_nc CLK Q 0 XNORT_CORE
.ends XNORT


.subckt AO21T A B C CLK Q
X1 A B CLK n1 AND2T
X2 C CLK cd DFFT
X3 n1 cd CLK Q OR2T
.ends AO21T

.subckt AOI21T A B C CLK Q
X1 A B C CLK n2 AO21T
X2 n2 CLK Q NOTT
.ends AOI21T

.subckt OA21T A B C CLK Q
X1 A B CLK n1 OR2T
X2 C CLK cd DFFT
X3 n1 cd CLK Q AND2T
.ends OA21T

.subckt OAI21T A B C CLK Q
X1 A B C CLK n2 OA21T
X2 n2 CLK Q NOTT
.ends OAI21T

.subckt MAJ3 A B C CLK Q
XspA A a1 a2 SPLIT
XspB B b1 b2 SPLIT
XspC C c1 c2 SPLIT
X1 a1 b1 CLK n1 AND2T
X2 b2 c1 CLK n2 AND2T
X3 a2 c2 CLK n3 AND2T
X4 n1 n2 CLK n4 OR2T
Xd3 n3 CLK n3d DFFT
X5 n4 n3d CLK Q OR2T
.ends MAJ3

.subckt MAJ3T A B C CLK Q
X1 A B C CLK Q MAJ3
.ends MAJ3T

.subckt FAT A B CIN CLK SUM COUT
XspA A a1 a2 SPLIT
XspB B b1 b2 SPLIT
XspC CIN c1 c2 SPLIT
X1 a1 b1 CLK n1 XORT
Xdc c1 CLK cd DFFT
X2 n1 cd CLK s1 XORT
Xdsum1 s1 CLK SUM DFFT
X3 a2 b2 c2 CLK COUT MAJ3
.ends FAT
