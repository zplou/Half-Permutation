## Dcov.new for computing the test statistics
## DcovP.test for Half-Permutation procedure
## input of DcovP.test 
   ## n*p matrix X
   ## n*q matrix Y
   ## number of random permutations B
## output of DcovP.test
   ## p-value for distance correlation
   ## p-value for HSIC with Gaussian kernel 
   ## p-value for HSIC with Laplacian kernel 



#################################################################
Dcov.new = function(DX,DY){
	n = nrow(DX)
	In = matrix(1,n,n)
##---------------------------------------------------------------
	tmp.A = In%*%DX
	A = DX-(tmp.A+t(tmp.A))/(n-2)+sum(DX)*In/(n-1)/(n-2)
	tmp.B = In%*%DY
	B = DY-(tmp.B+t(tmp.B))/(n-2) + sum(DY)*In/(n-1)/(n-2)
	z1 = sum(A*B)-sum(diag(A*B))
	z1 = z1/n/(n-3)
	z2 = sum(A*A)-sum(diag(A*A))
	z2 = z2/n/(n-3)
	z3 = sum(B*B)-sum(diag(B*B))
	z3 = z3/n/(n-3)
	z4 = z1/sqrt(z2)/sqrt(z3)
	zzE = c(z1,z2,z3,z4)
##---------------------------------------------------------------
	Idx.upper = upper.tri(In)
	GX = median(DX[Idx.upper]); GY = median(DY[Idx.upper])
##---------------------------------------------------------------
	DGX = 1-exp(-(DX/GX)^2/2); DGY = 1-exp(-(DY/GY)^2/2)
	tmp.A = In%*%DGX
	A = DGX-(tmp.A+t(tmp.A))/(n-2)+sum(DGX)*In/(n-1)/(n-2)
	tmp.B = In%*%DGY
	B = DGY-(tmp.B+t(tmp.B))/(n-2)+sum(DGY)*In/(n-1)/(n-2)
	z1 = sum(A*B)-sum(diag(A*B))
	z1 = z1/n/(n-3)
	z2 = sum(A*A)-sum(diag(A*A))
	z2 = z2/n/(n-3)
	z3 = sum(B*B)-sum(diag(B*B))
	z3 = z3/n/(n-3)
	z4 = z1/sqrt(z2)/sqrt(z3)
	zzG = c(z1,z2,z3,z4)
##----------------------------------------------------------------
	DLX = 1-exp(-DX/GX); DLY = 1-exp(-DY/GY)
	tmp.A = In%*%DLX
	A = DLX-(tmp.A+t(tmp.A))/(n-2)+sum(DLX)*In/(n-1)/(n-2)
	tmp.B = In%*%DLY
	B = DLY-(tmp.B+t(tmp.B))/(n-2)+sum(DLY)*In/(n-1)/(n-2)
	z1 = sum(A*B)-sum(diag(A*B))
	z1 = z1/n/(n-3)
	z2 = sum(A*A)-sum(diag(A*A))
	z2 = z2/n/(n-3)
	z3 = sum(B*B)-sum(diag(B*B))
	z3 = z3/n/(n-3)
	z4 = z1/sqrt(z2)/sqrt(z3)
	zzL = c(z1,z2,z3,z4)
##----------------------------------------------------------------
	z = c(zzE,zzG,zzL)
	return(z)
}
##################################################################
##################################################################
##################################################################
DcovP.test = function(X,Y,B){
	n = nrow(X); m = n/2
##--------------------------------------------------------------------------------------------
	DX = dist(X); DX = as.matrix(DX)
	DY = dist(Y); DY = as.matrix(DY)
	Qcov = Dcov.new(DX,DY)
##--------------------------------------------------------------------------------------------
	QE = Qcov[1]; RE = Qcov[4]; RE0 = RE
	QG = Qcov[5]; RG = Qcov[8]; RG0 = RG
	QL = Qcov[9]; RL = Qcov[12]; RL0 = RL
##----------------------------------------------------------------------
	RE.S = numeric(B); RG.S = numeric(B); RL.S = numeric(B)
	RE.Sc = numeric(B); RG.Sc = numeric(B); RL.Sc = numeric(B)
##----------------------------------------------------------------------
	for(i in 1:B){
		IdxP = sample(1:n)
##--------------------------------------------------------------------------------------------
		IdxH = IdxP[1:m]; IdxHc = IdxP[(m+1):n]
##--------------------------------------------------------------------------------------------
		DX.H = DX[IdxH,IdxH]; DY.Hc = DY[IdxHc,IdxHc]
		tmp.QS = Dcov.new(DX.H,DY.Hc)		
##--------------------------------------------------------------------------------------------
		RE.S[i] = tmp.QS[4]*sqrt((m-1)/2/(n-1))
		RG.S[i] = tmp.QS[8]*sqrt((m-1)/2/(n-1))
		RL.S[i] = tmp.QS[12]*sqrt((m-1)/2/(n-1))
##----------------------------------------------------------------------
		DX.Hc = DX[IdxHc,IdxHc]; DY.H = DY[IdxH,IdxH]
		tmp.Qc = Dcov.new(DX.Hc,DY.H)
##--------------------------------------------------------------------------------------------
		RE.Sc[i] = tmp.Qc[4]*sqrt((m-1)/2/(n-1))
		RG.Sc[i] = tmp.Qc[8]*sqrt((m-1)/2/(n-1))
		RL.Sc[i] = tmp.Qc[12]*sqrt((m-1)/2/(n-1))	
	}
	RE.N = c(RE.S,RE.Sc); RG.N = c(RG.S,RG.Sc); RL.N = c(RL.S,RL.Sc)
##----------------------------------------------------------------------
##----------------------------------------------------------------------
	p.ENR = mean(RE0>RE.N); p.GNR = mean(RG0>RG.N); p.LNR = mean(RL0>RL.N)
##----------------------------------------------------------------------
	w = c(p.ENR,p.GNR,p.LNR)
	return(w)
}
################################################################
################################################################

