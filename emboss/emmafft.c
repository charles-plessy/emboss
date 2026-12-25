/* @source emmafft application
**
** EMBOSS interface to MAFFT
** @@
**
** This program is free software; you can redistribute it and/or
** modify it under the terms of the GNU General Public License
** as published by the Free Software Foundation; either version 2
** of the License, or (at your option) any later version.
**
** This program is distributed in the hope that it will be useful,
** but WITHOUT ANY WARRANTY; without even the implied warranty of
** MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
** GNU General Public License for more details.
**
** You should have received a copy of the GNU General Public License
** along with this program; if not, write to the Free Software
** Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA  02111-1307, USA.
******************************************************************************/

#include "emboss.h"
#include <ctype.h>
#include <string.h>

/* In Windows allow getpid() without setting _CRT_NONSTDC_NO_DEPRECATE */
#ifdef WIN32
#include <process.h>
#define getpid _getpid
#endif

static ajuint emmafft_input(AjPSeqall seqall, const AjPStr fname,
			    AjPList seqlist, AjBool *Pprotein);
static AjBool emmafft_output(const AjPStr fname, const AjPList seqlist,
			     AjBool protein, AjBool reorder,
			     AjPSeqset outset, AjPStr *Pmsg);
static AjBool emmafft_thread(const AjPStr row, const AjPStr residues,
			     AjPStr *Pstr);




/* @prog emmafft **************************************************************
**
** Multiple alignment program - interface to the MAFFT program
**
******************************************************************************/

int main(int argc, char **argv)
{
    AjPSeqall seqall;
    AjPSeqout seqout;
    AjPStr method;
    AjBool reorder;
    ajint  threads;
    AjBool progress;

    AjPList seqlist;
    AjPSeqset outset;
    AjPSeq seq       = NULL;
    AjPStr infname   = NULL;
    AjPStr outfname  = NULL;
    AjPStr cmd       = NULL;
    AjPStr msg       = NULL;
    AjBool protein   = ajFalse;
    AjBool ok        = ajTrue;
    const char *strategy;
    ajuint nseq;

    embInit("emmafft", argc, argv);

    seqall   = ajAcdGetSeqall("sequence");
    method   = ajAcdGetListSingle("method");
    reorder  = ajAcdGetBoolean("reorder");
    threads  = ajAcdGetInt("threads");
    progress = ajAcdGetBoolean("progress");
    seqout   = ajAcdGetSeqoutset("outseq");

    if(ajStrMatchC(method, "fftns1"))
	strategy = "--retree 1 --maxiterate 0";
    else if(ajStrMatchC(method, "fftns2"))
	strategy = "--retree 2 --maxiterate 0";
    else if(ajStrMatchC(method, "fftnsi"))
	strategy = "--retree 2 --maxiterate 2";
    else if(ajStrMatchC(method, "linsi"))
	strategy = "--localpair --maxiterate 1000";
    else if(ajStrMatchC(method, "ginsi"))
	strategy = "--globalpair --maxiterate 1000";
    else if(ajStrMatchC(method, "einsi"))
	strategy = "--ep 0 --genafpair --maxiterate 1000";
    else
	strategy = "--auto";

    /*
    ** Temporary files in the current directory, as emma does.
    ** The process number makes the names unique on one computer,
    ** the random number makes a clash unlikely in a directory shared
    ** by several computers.
    */
    ajFmtPrintS(&infname, "%08d.%d.emmafft", (ajint) getpid(),
		ajRandomNumber());
    ajFmtPrintS(&outfname, "%S.out", infname);
    ajStrAppendC(&infname, ".in");

    seqlist = ajListNew();
    outset  = ajSeqsetNew();

    nseq = emmafft_input(seqall, infname, seqlist, &protein);

    if(nseq > 1)
    {
	ajFmtPrintS(&cmd, "\"%S\" %s %s", ajAcdGetpathC("mafft"), strategy,
		    protein ? "--amino" : "--nuc");

	if(reorder)
	    ajStrAppendC(&cmd, " --reorder");

	if(threads != 1)
	    ajFmtPrintAppS(&cmd, " --thread %d", threads ? threads : -1);

	if(!progress)
	    ajStrAppendC(&cmd, " --quiet");

	ajFmtPrintAppS(&cmd, " %S", infname);

	ajDebug("Executing '%S'\n", cmd);

	/* mafft writes the alignment to standard output */
	if(ajSysExecOutnameS(cmd, outfname))
	{
	    ajFmtPrintS(&msg, "failed%s", progress ? "" :
			": give -progress to see its messages");
	    ok = ajFalse;
	}
	else
	    ok = emmafft_output(outfname, seqlist, protein, reorder,
				outset, &msg);
    }
    else if(nseq == 1)
    {
	ajWarn("Only one sequence: written without running mafft");
	ok = emmafft_output(infname, seqlist, protein, reorder,
			    outset, &msg);
    }

    ajSysFileUnlinkS(infname);

    if(ajFilenameExists(outfname))
	ajSysFileUnlinkS(outfname);

    if(!nseq)
	ajDie("No sequence to align");

    if(!ok)
	ajDie("%S %S", ajAcdGetpathC("mafft"), msg);

    ajSeqoutWriteSet(seqout, outset);
    ajSeqoutClose(seqout);

    while(ajListPop(seqlist, (void**) &seq))
	ajSeqDel(&seq);

    ajListFree(&seqlist);
    ajSeqsetDel(&outset);
    ajSeqallDel(&seqall);
    ajSeqoutDel(&seqout);
    ajStrDel(&method);
    ajStrDel(&infname);
    ajStrDel(&outfname);
    ajStrDel(&cmd);
    ajStrDel(&msg);

    embExit();

    return 0;
}




/* @funcstatic emmafft_input **************************************************
**
** Writes the sequences to a FASTA file for the aligner, under the names
** s0, s1 ... and keeps a copy of each.
**
** The aligner receives the standard residue codes only. Any other symbol
** is written as X (protein) or N (nucleotide): programs differ in what
** they do with them. emmafft_output puts the original symbols back.
**
** @param [u] seqall [AjPSeqall] Input sequences
** @param [r] fname [const AjPStr] Name of the file to write
** @param [u] seqlist [AjPList] Copies of the sequences written
** @param [w] Pprotein [AjBool*] True if the first sequence is a protein
** @return [ajuint] Number of sequences written
** @@
******************************************************************************/

static ajuint emmafft_input(AjPSeqall seqall, const AjPStr fname,
			    AjPList seqlist, AjBool *Pprotein)
{
    AjPSeqout tmpout;
    AjPSeq seq    = NULL;
    AjPSeq tmpseq = NULL;
    AjPStr name   = NULL;
    AjPStr str    = NULL;
    const char *codes = "";
    char *cp;
    ajuint nseq = 0;

    tmpout = ajSeqoutNew();

    if(!ajSeqoutOpenFilename(tmpout, fname))
	ajDie("Cannot write the temporary file '%S'", fname);

    ajSeqoutSetFormatC(tmpout, "fasta");

    while(ajSeqallNext(seqall, &seq))
    {
	ajSeqTrim(seq);

	if(!ajSeqGetLen(seq))
	{
	    ajWarn("Sequence '%S' has no residues, ignored",
		   ajSeqGetNameS(seq));
	    continue;
	}

	if(!nseq)
	{
	    *Pprotein = ajSeqIsProt(seq);
	    codes = *Pprotein ? "ACDEFGHIKLMNPQRSTVWYBZX" : "ACGTURYKMSWBDHVN";
	}

	ajStrAssignS(&str, ajSeqGetSeqS(seq));

	for(cp = ajStrGetuniquePtr(&str); *cp; cp++)
	    if(!strchr(codes, toupper((unsigned char) *cp)))
		*cp = *Pprotein ? 'X' : 'N';

	ajFmtPrintS(&name, "s%u", nseq++);
	tmpseq = ajSeqNewNameS(str, name);
	ajSeqoutWriteSeq(tmpout, tmpseq);
	ajSeqDel(&tmpseq);

	ajListPushAppend(seqlist, ajSeqNewSeq(seq));
    }

    ajSeqoutClose(tmpout);
    ajSeqoutDel(&tmpout);
    ajSeqDel(&seq);
    ajStrDel(&name);
    ajStrDel(&str);

    return nseq;
}




/* @funcstatic emmafft_output *************************************************
**
** Reads the alignment written by the aligner and builds the output set:
** the gaps of the alignment, the residues, names and descriptions of
** the input sequences.
**
** @param [r] fname [const AjPStr] Name of the alignment file (FASTA)
** @param [r] seqlist [const AjPList] Input sequences
** @param [r] protein [AjBool] True for protein sequences
** @param [r] reorder [AjBool] True to keep the order of the alignment file,
**                             false to restore the input order
** @param [u] outset [AjPSeqset] Aligned sequences
** @param [w] Pmsg [AjPStr*] What went wrong, on failure
** @return [AjBool] True on success
** @@
******************************************************************************/

static AjBool emmafft_output(const AjPStr fname, const AjPList seqlist,
			     AjBool protein, AjBool reorder,
			     AjPSeqset outset, AjPStr *Pmsg)
{
    AjPSeqin seqin;
    AjPSeqset aln;
    AjPSeq *seqs = NULL;
    AjPSeq seq;
    AjPStr usa  = NULL;
    AjPStr name = NULL;
    AjPStr str  = NULL;
    ajuint *rowof;	  /* row of each input sequence, counted from 1 */
    ajuint *inputof;	  /* input sequence of each row */
    ajuint nseq;
    ajuint i;
    ajuint j;
    ajuint k;
    AjBool ok = ajTrue;

    nseq = (ajuint) ajListToarray(seqlist, (void***) &seqs);

    AJCNEW0(rowof, nseq);
    AJCNEW0(inputof, nseq);

    ajFmtPrintS(&usa, "fasta::%S", fname);
    seqin = ajSeqinNew();
    ajSeqinUsa(&seqin, usa);
    aln = ajSeqsetNew();

    if(!ajSeqsetRead(aln, seqin))
    {
	ajFmtPrintS(Pmsg, "wrote no alignment");
	ok = ajFalse;
    }
    else if(ajSeqsetGetSize(aln) != nseq)
    {
	ajFmtPrintS(Pmsg, "wrote %u sequences for %u",
		    ajSeqsetGetSize(aln), nseq);
	ok = ajFalse;
    }

    for(k = 0; ok && k < nseq; k++)
    {
	i = nseq;
	ajFmtScanS(ajSeqsetGetseqNameS(aln, k), "s%u", &i);
	ajFmtPrintS(&name, "s%u", i);

	if(i >= nseq || rowof[i] ||
	   !ajStrMatchS(name, ajSeqsetGetseqNameS(aln, k)))
	{
	    ajFmtPrintS(Pmsg, "wrote the unexpected sequence name '%S'",
			ajSeqsetGetseqNameS(aln, k));
	    ok = ajFalse;
	}
	else
	{
	    rowof[i]   = k + 1;
	    inputof[k] = i;
	}
    }

    for(j = 0; ok && j < nseq; j++)
    {
	if(reorder)
	{
	    k = j;
	    i = inputof[k];
	}
	else
	{
	    i = j;
	    k = rowof[i] - 1;
	}

	if(!emmafft_thread(ajSeqsetGetseqSeqS(aln, k), ajSeqGetSeqS(seqs[i]),
			   &str))
	{
	    ajFmtPrintS(Pmsg, "changed the number of residues of '%S'",
			ajSeqGetNameS(seqs[i]));
	    ok = ajFalse;
	    break;
	}

	seq = ajSeqNew();

	if(protein)
	    ajSeqSetProt(seq);
	else
	    ajSeqSetNuc(seq);

	ajSeqAssignNameS(seq, ajSeqGetNameS(seqs[i]));
	ajSeqAssignAccS(seq, ajSeqGetAccS(seqs[i]));
	ajSeqAssignSvS(seq, ajSeqGetSvS(seqs[i]));
	ajSeqAssignGiS(seq, ajSeqGetGiS(seqs[i]));
	ajSeqAssignDescS(seq, ajSeqGetDescS(seqs[i]));
	ajSeqAssignSeqS(seq, str);

	ajSeqsetApp(outset, seq);
	ajSeqDel(&seq);
    }

    ajSeqinDel(&seqin);
    ajSeqsetDel(&aln);
    ajStrDel(&usa);
    ajStrDel(&name);
    ajStrDel(&str);
    AJFREE(seqs);
    AJFREE(rowof);
    AJFREE(inputof);

    return ok;
}




/* @funcstatic emmafft_thread *************************************************
**
** Copies an alignment row, with each residue replaced by the next residue
** of the input sequence.
**
** @param [r] row [const AjPStr] Alignment row: residues and '-' for gaps
** @param [r] residues [const AjPStr] Residues of the input sequence
** @param [w] Pstr [AjPStr*] Alignment row with the input residues
** @return [AjBool] True if the row has as many residues as the input
** @@
******************************************************************************/

static AjBool emmafft_thread(const AjPStr row, const AjPStr residues,
			     AjPStr *Pstr)
{
    const char *cq;
    char *cp;

    cq = ajStrGetPtr(residues);

    ajStrAssignS(Pstr, row);

    for(cp = ajStrGetuniquePtr(Pstr); *cp; cp++)
	if(*cp != '-')
	{
	    if(!*cq)
		return ajFalse;

	    *cp = *cq++;
	}

    return (*cq) ? ajFalse : ajTrue;
}
